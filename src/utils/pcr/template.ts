// =============================================================================
// Template and amplicon features that change amplification efficiency.
//
// 1. Denaturation. The fraction of product strands that separate at the
//    denaturation temperature comes from the melt model (melt.ts: Ising
//    model anchored to empirical long-DNA Tm, Mg2+ as a Na+ equivalent, DMSO),
//    so denaturation and the melt curve agree. longDuplexTm() keeps the
//    simple closed form (Frank-Kamenetskii at the Na+ equivalent) as a
//    cross-check.
// 2. Primer-site accessibility. The template strand around each site
//    (site ± 20 nt) is folded at the annealing temperature (fold.ts). If the
//    MFE structure pairs any base of the site, the site is free only a
//    fraction p_open = 1/(1 + e^(−ΔG/RT)) of the time (two-state competition).
// 3. Polymerase stalling on template structure inside the amplicon. Passive
//    unwinding: the polymerase can step only when the base pair ahead is
//    open (Betterton & Jülicher 2005 Phys Rev E 71:011904), so it waits at
//    every pair of a stem, about e^(−ΔG_stack/RT)/v each (see
//    structurePause). Real polymerases partly destabilise the fork, so this
//    is an upper bound on pausing. Windows of
//    40 nt every 20 nt at the extension temperature; amplicons > 2 kb are
//    not scanned (too slow in a browser).
// 4. Template integrity. With random strand breaks or blocking lesions at
//    mean spacing S, the fraction of template molecules that are intact over
//    an amplicon of length L is e^(−L/S) (Poisson; the basis of long-amplicon
//    qPCR damage assays, Ayala-Torres et al. 2000 Methods 22:135).
// =============================================================================

import { gcFraction, reverseComplement } from "./sequence";
import { foldHairpin } from "./thermo/fold";
import {
  DMSO_TM_PER_PCT,
  KELVIN,
  NN_WC,
  R,
  saltEntropy,
  sodiumEquivalent,
  type SaltConditions,
} from "./thermo/nn";
import { phi } from "./math";
import {
  associationLogK,
  fractionBoundAt,
  frankKamenetskiiTm,
  separationTm,
  unpairedFraction,
} from "./melt";

export const DENATURE_SIGMA_C = 1.5; // ASSUMED
export const DOMAIN_BP = 100;
export const SITE_FLANK = 20;
export const PAUSE_WINDOW = 40;
export const PAUSE_STEP = 20;
export const MAX_SCAN_BP = 2000;

/** Wetmur 1991 long-duplex Tm for Na+ only (M), °C */
export function wetmurTm(gc: number, lengthBp: number, naM: number): number {
  return (
    81.5 + 16.6 * Math.log10(naM / (1 + 0.7 * naM)) + 41 * gc - 500 / lengthBp
  );
}

/**
 * Closed-form long-duplex Tm in the reaction buffer, °C: Frank-Kamenetskii
 * (1971) at the von Ahsen Na+ equivalent of the buffer, Wetmur's
 * −500/L length term and DMSO. Cross-check for the melt model.
 */
export function longDuplexTm(
  gc: number,
  lengthBp: number,
  salt: SaltConditions,
): number {
  return (
    frankKamenetskiiTm(gc, sodiumEquivalent(salt, "equilibrium")) -
    500 / lengthBp -
    DMSO_TM_PER_PCT * (salt.dmsoPct ?? 0)
  );
}

/**
 * Strand-separation temperature of a product from the melt model (melt.ts),
 * so denaturation and the melt curve come from the same model. Strand
 * concentration taken as 10 nM (it matters little for long products).
 */
export const DENATURE_STRAND_M = 1e-8;
export function domainTm(seq: string, salt: SaltConditions): number {
  return separationTm(seq, salt, { strandM: DENATURE_STRAND_M });
}

/** Fraction of product strands separated at the denaturation temperature */
export function denatureFractionOf(
  seq: string,
  denatureC: number,
  salt: SaltConditions,
): number {
  return (
    1 - fractionBoundAt(seq, denatureC, salt, { strandM: DENATURE_STRAND_M })
  );
}

/**
 * Strand separation depends on the product's own concentration (two strands
 * must find each other to stay paired), so it is much easier early in the
 * run than at the plateau. The association constant K does not depend on
 * concentration, so one ln K per product gives the exact separated fraction
 * at any concentration: separatedAt(lnK, C) = u(K·C) (melt.ts
 * unpairedFraction, two-strand mass action).
 */
export function denatureLogK(
  seq: string,
  denatureC: number,
  salt: SaltConditions,
): number {
  return associationLogK(seq, denatureC, salt);
}
export function separatedAt(logK: number, strandM: number): number {
  return unpairedFraction(logK + Math.log(Math.max(strandM, 1e-30)));
}

/** Legacy two-parameter form: Φ((T_den − Tm)/σ) */
export function denatureFraction(tmDomain: number, denatureC: number): number {
  return phi((denatureC - tmDomain) / DENATURE_SIGMA_C);
}

/** Fraction of time a primer site is free of template secondary structure */
export function siteAccessibility(
  strand: string,
  siteStart: number,
  siteEnd: number,
  tC: number,
  salt: SaltConditions,
): { open: number; dG: number | null } {
  const from = Math.max(0, siteStart - SITE_FLANK);
  const to = Math.min(strand.length, siteEnd + SITE_FLANK);
  const window = strand.slice(from, to);
  if (window.length < 10 || /[^ACGT]/.test(window))
    return { open: 1, dG: null };
  // DMSO destabilises template structure as it does duplexes: evaluate at
  // the DMSO-equivalent temperature, as the melt model does
  const tEff = tC + DMSO_TM_PER_PCT * (salt.dmsoPct ?? 0);
  const f = foldHairpin(window, salt, tEff);
  if (!f) return { open: 1, dG: null };
  const s0 = siteStart - from;
  const s1 = siteEnd - from;
  const touches = f.pairs.some(
    ([i, j]) => (i >= s0 && i < s1) || (j >= s0 && j < s1),
  );
  if (!touches) return { open: 1, dG: null };
  const RT = (R * (tEff + KELVIN)) / 1000;
  return { open: 1 / (1 + Math.exp(-f.dG / RT)), dG: f.dG };
}

/**
 * Expected pause (s) for a polymerase copying `templateStrand` (5'→3'; the
 * polymerase reads it 3'→5') caused by hairpins at the extension temperature.
 *
 * Passive unwinding (Betterton & Jülicher 2005): the polymerase steps only
 * when the base pair ahead is open, so its rate there is v·p_open. A stem is
 * opened from the outside in; the next pair is free either by fraying (cost
 * of one stack, ΔG_stack) or by the whole remaining hairpin melting (ΔG_rem),
 * whichever is likelier. Each pair therefore costs
 *   (1/p_open − 1)/v ≈ min(e^(−ΔG_stack/RT), e^(−ΔG_rem/RT))/v
 * beyond the normal step, weighted by the chance the hairpin is folded when
 * the polymerase arrives. Pairs across bulges or internal loops cost nothing
 * extra. Real polymerases also destabilise the fork, so this is still an
 * upper bound.
 */
export function structurePause(
  templateStrand: string,
  tC: number,
  salt: SaltConditions,
  rateNtPerS: number,
): { seconds: number; worstDG: number | null } {
  if (templateStrand.length > MAX_SCAN_BP || /[^ACGT]/.test(templateStrand))
    return { seconds: 0, worstDG: null };
  // DMSO lowers structure stability like a higher temperature (as above)
  tC = tC + DMSO_TM_PER_PCT * (salt.dmsoPct ?? 0);
  const T = tC + KELVIN;
  const RT = (R * T) / 1000;
  const saltStep = saltEntropy(1, sodiumEquivalent(salt, "primer3"));
  const seen = new Set<string>();
  let seconds = 0;
  let worst: number | null = null;
  for (let i = 0; i < templateStrand.length; i += PAUSE_STEP) {
    const w = templateStrand.slice(i, i + PAUSE_WINDOW);
    if (w.length < 12) break;
    const f = foldHairpin(w, salt, tC);
    if (!f) continue;
    // the same hairpin is seen by overlapping windows: count it once
    const key = f.pairs.map(([a, b]) => `${a + i}:${b + i}`).join(",");
    if (seen.has(key)) continue;
    seen.add(key);
    worst = worst == null ? f.dG : Math.min(worst, f.dG);
    const folded = 1 / (1 + Math.exp(f.dG / RT));
    // outermost pair first (the polymerase meets the 3' side of the stem)
    const stem = [...f.pairs].sort((a, b) => a[0] - b[0]);
    let rem = f.dG;
    let wait = 0;
    for (let k = 0; k < stem.length; k++) {
      const [a, b] = stem[k]!;
      const next = stem[k + 1];
      let stack = 0;
      if (next && next[0] === a + 1 && next[1] === b - 1) {
        const p = NN_WC[w[a]! + w[a + 1]!];
        // Watson–Crick stacks only; G·T wobbles are treated as free
        if (p && pairsWC(w[a + 1]!, w[b - 1]!) && pairsWC(w[a]!, w[b]!))
          stack = p[0] - (T * (p[1] + saltStep)) / 1000;
      }
      const cost = Math.min(Math.exp(-stack / RT), Math.exp(-rem / RT));
      // extra wait per pair = (1/p_open − 1)/v = K/v; pairs across a bulge
      // or loop (no stack) cost nothing extra
      if (stack !== 0) wait += cost;
      rem -= stack;
    }
    seconds += (folded * wait) / rateNtPerS;
  }
  return { seconds, worstDG: worst };
}

const WC: Record<string, string> = { A: "T", T: "A", G: "C", C: "G" };
const pairsWC = (x: string, y: string) => WC[x] === y;

/** Fraction of template molecules intact over `lengthBp` (mean fragment / lesion spacing S) */
export function integrityFraction(
  lengthBp: number,
  meanFragmentBp?: number,
): number {
  if (
    !meanFragmentBp ||
    !Number.isFinite(meanFragmentBp) ||
    meanFragmentBp <= 0
  )
    return 1;
  return Math.exp(-lengthBp / meanFragmentBp);
}

/** Strand helpers for a product sequence P (top strand, starts with primer A) */
export function productStrands(P: string) {
  return { top: P, bottom: reverseComplement(P) };
}
