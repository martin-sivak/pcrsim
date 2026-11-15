// =============================================================================
// Nearest-neighbour duplex thermodynamics and melting temperature.
//
// Sources
// - Stacking ΔH/ΔS and initiation: SantaLucia J. (1998) "A unified view of
//   polymer, dumbbell, and oligonucleotide DNA nearest-neighbor
//   thermodynamics", PNAS 95:1460–1465, Table 2 (unified set, 1 M NaCl).
//   The Watson–Crick stacks are identical in SantaLucia & Hicks (2004)
//   Annu Rev Biophys Biomol Struct 33:415–440.
// - Monovalent salt (Primer3-compatible mode): SantaLucia 1998 entropy
//   correction ΔS += 0.368 · (N−1) · ln[Na+].
// - Mg2+ in Primer3-compatible mode: von Ahsen et al. (2001) Clin Chem
//   47:1956–1961, [Na+]eq = [Mon+] + 120·√([Mg2+] − [dNTP]) (mM).
// - Default mode: Owczarzy et al. (2004) Biochemistry 43:3537–3554 for
//   monovalent ions and Owczarzy et al. (2008) Biochemistry 47:5336–5353 for
//   Mg2+ with dNTP chelation (Ka = 3·10^4 M^-1), including their switching
//   rule on R = √[Mg2+]/[Mon+].
// - Tm for non-self-complementary duplexes uses C_T/4 and for
//   self-complementary ones C_T (SantaLucia 1998, eq. 3), the convention used
//   by Primer3, so values are comparable with Primer3 and IDT tools.
// - DMSO: Tm − 0.75 °C per % (v/v), von Ahsen et al. (2001) Clin Chem
//   47:1956 (SE 1.76 °C over 217 duplexes with the NN model). Applied as a
//   shift of the final Tm, as in that paper.
// - Betaine: no validated oligonucleotide Tm correction exists (Rees et al.
//   1993 Biochemistry 32:137 only establish isostability at 5.2 M), so it is
//   not modelled.
// =============================================================================

import { gcFraction, isSelfComplementary } from "../sequence";

/** Gas constant, cal/(K·mol) */
export const R = 1.987;
export const KELVIN = 273.15;

/** [ΔH kcal/mol, ΔS cal/(K·mol)] keyed by top-strand dinucleotide 5'→3' */
export const NN_WC: Record<string, readonly [number, number]> = {
  AA: [-7.9, -22.2],
  TT: [-7.9, -22.2],
  AT: [-7.2, -20.4],
  TA: [-7.2, -21.3],
  CA: [-8.5, -22.7],
  TG: [-8.5, -22.7],
  GT: [-8.4, -22.4],
  AC: [-8.4, -22.4],
  CT: [-7.8, -21.0],
  AG: [-7.8, -21.0],
  GA: [-8.2, -22.2],
  TC: [-8.2, -22.2],
  CG: [-10.6, -27.2],
  GC: [-9.8, -24.4],
  GG: [-8.0, -19.9],
  CC: [-8.0, -19.9],
};

/** SantaLucia 1998 initiation, applied once per duplex end */
const INIT_GC: readonly [number, number] = [0.1, -2.8];
const INIT_AT: readonly [number, number] = [2.3, 4.1];
const SYMMETRY_DS = -1.4;

export interface DuplexParams {
  /** kcal/mol, 1 M NaCl */
  dH: number;
  /** cal/(K·mol), 1 M NaCl */
  dS: number;
  /** base pairs in the duplex */
  length: number;
  /** GC fraction of the paired bases */
  gc: number;
  selfComplementary: boolean;
}

export interface SaltConditions {
  /** Monovalent cations (Na+ + K+ + Tris+/2), mM */
  monovalentMm: number;
  /** Total Mg2+, mM */
  mgMm: number;
  /** Total dNTP (all four), mM */
  dntpMm: number;
  /** Oligo (primer) strand concentration, nM */
  oligoNm: number;
  /** "owczarzy2008" (default) or "santalucia1998" (Primer3 default settings) */
  method?: "owczarzy2008" | "santalucia1998";
  /** DMSO, % (v/v) */
  dmsoPct?: number;
  /**
   * Free Mg2+ in mM, if known (e.g. from the kinetic model, where
   * pyrophosphate also binds Mg2+). Overrides the dNTP chelation estimate.
   */
  mgFreeMm?: number;
}

/** von Ahsen et al. 2001 */
export const DMSO_TM_PER_PCT = 0.75;

export const DEFAULT_SALT: SaltConditions = {
  monovalentMm: 50,
  mgMm: 1.5,
  dntpMm: 0.8,
  oligoNm: 250,
  method: "owczarzy2008",
};

const endInit = (base: string) =>
  base === "G" || base === "C" ? INIT_GC : INIT_AT;

/** ΔH/ΔS of a perfectly matched duplex at 1 M NaCl */
export function nnParams(seq: string): DuplexParams {
  let dH = 0;
  let dS = 0;
  for (let i = 0; i < seq.length - 1; i++) {
    const p = NN_WC[seq.slice(i, i + 2)];
    if (!p)
      throw new Error(`Non-ACGT dinucleotide at ${i}: ${seq.slice(i, i + 2)}`);
    dH += p[0];
    dS += p[1];
  }
  const a = endInit(seq[0]!);
  const b = endInit(seq[seq.length - 1]!);
  dH += a[0] + b[0];
  dS += a[1] + b[1];
  const selfComplementary = isSelfComplementary(seq);
  if (selfComplementary) dS += SYMMETRY_DS;
  return { dH, dS, length: seq.length, gc: gcFraction(seq), selfComplementary };
}

/** Free Mg2+ after chelation by dNTPs (Owczarzy 2008, eq. 14), M */
export function freeMg(mgM: number, dntpM: number, ka = 3e4): number {
  if (dntpM <= 0) return mgM;
  const b = ka * dntpM - ka * mgM + 1;
  return (-b + Math.sqrt(b * b + 4 * ka * mgM)) / (2 * ka);
}

/**
 * Na+-equivalent concentration (von Ahsen 2001), M.
 * "primer3": free Mg2+ = Mg − chelators (dNTP, and pyrophosphate during a
 *   run), Primer3's convention, kept for the
 *   oligo Tm (SantaLucia salt mode) and structure energies so they stay
 *   comparable with Primer3.
 * "equilibrium": free Mg2+ from the dNTP binding equilibrium (freeMg), as
 *   in the Owczarzy correction and the kinetics. Used for long DNA, where
 *   the subtraction made melting step by ~1.4 °C as Mg2+ crossed the dNTP
 *   concentration and disagreed with the kinetic run by up to 4 °C.
 */
export function sodiumEquivalent(
  c: SaltConditions,
  mode: "primer3" | "equilibrium" = "primer3",
): number {
  // "primer3" always applies its own rule to the chelator total (dntpMm,
  // which the kinetics keep current as dNTP + pyrophosphate), so a supplied
  // equilibrium value never silently replaces it
  const free =
    mode === "primer3"
      ? Math.max(0, c.mgMm - c.dntpMm)
      : c.mgFreeMm != null
        ? c.mgFreeMm
        : freeMg(c.mgMm / 1000, c.dntpMm / 1000) * 1000;
  return (c.monovalentMm + 120 * Math.sqrt(free)) / 1000;
}

/** Entropy salt correction (SantaLucia 1998), cal/(K·mol) */
export function saltEntropy(phosphates: number, naM: number): number {
  return 0.368 * phosphates * Math.log(naM);
}

/** Effective strand concentration term in the Tm equation, M */
function ctTerm(p: DuplexParams, oligoNm: number): number {
  const ct = oligoNm * 1e-9;
  return p.selfComplementary ? ct : ct / 4;
}

/** Tm at 1 M Na+, kelvin */
function tm1M(p: DuplexParams, oligoNm: number): number {
  return (p.dH * 1000) / (p.dS + R * Math.log(ctTerm(p, oligoNm)));
}

/**
 * Owczarzy 2004/2008 salt correction to 1/Tm (K^-1).
 * Returns 0 when there are no cations (correction undefined; caller warns).
 */
export function owczarzyCorrection(p: DuplexParams, c: SaltConditions): number {
  return owczarzyTerms(p.gc, p.length, c);
}

/**
 * Length-independent part of the Owczarzy 2004/2008 correction to 1/Tm
 * (K⁻¹) for a given GC fraction, i.e. the limit of long duplexes. Used for
 * PCR products, as an extrapolation beyond the 15–30 bp oligonucleotides
 * the correction was fitted on.
 */
export function owczarzyDelta(fGC: number, c: SaltConditions): number {
  return owczarzyTerms(fGC, Infinity, c);
}

function owczarzyTerms(fGC: number, nbp: number, c: SaltConditions): number {
  const mon = c.monovalentMm / 1000;
  const mg =
    c.mgFreeMm != null
      ? c.mgFreeMm / 1000
      : freeMg(c.mgMm / 1000, c.dntpMm / 1000);
  if (mon <= 0 && mg <= 0) return 0;
  // Owczarzy 2004, eq. 22: monovalent only
  const mono = () => {
    const l = Math.log(mon);
    return (4.29 * fGC - 3.95) * 1e-5 * l + 9.4e-6 * l * l;
  };
  if (mg <= 0) return mono();
  let a = 3.92e-5;
  const b = -9.11e-6;
  const cc = 6.26e-5;
  let d = 1.42e-5;
  const e = -4.82e-4;
  const f = 5.25e-4;
  let g = 8.31e-5;
  if (mon > 0) {
    const ratio = Math.sqrt(mg) / mon;
    if (ratio < 0.22) return mono();
    if (ratio < 6) {
      // Owczarzy 2008, eqs. 18–20: mixed Na+/Mg2+ regime
      const l = Math.log(mon);
      a = 3.92e-5 * (0.843 - 0.352 * Math.sqrt(mon) * l);
      d = 1.42e-5 * (1.279 - 4.03e-3 * l - 8.03e-3 * l * l);
      g = 8.31e-5 * (0.486 - 0.258 * l + 5.25e-3 * l * l * l);
    }
  }
  // Owczarzy 2008, eq. 16
  const lm = Math.log(mg);
  return (
    a +
    b * lm +
    fGC * (cc + d * lm) +
    (Number.isFinite(nbp)
      ? (1 / (2 * (nbp - 1))) * (e + f * lm + g * lm * lm)
      : 0)
  );
}

/** Melting temperature in °C at the given salt, strand concentration and DMSO */
export function tmFromParams(p: DuplexParams, c: SaltConditions): number {
  const dmso = DMSO_TM_PER_PCT * (c.dmsoPct ?? 0);
  if ((c.method ?? "owczarzy2008") === "santalucia1998") {
    const dS = p.dS + saltEntropy(p.length - 1, sodiumEquivalent(c));
    return (
      (p.dH * 1000) / (dS + R * Math.log(ctTerm(p, c.oligoNm))) - KELVIN - dmso
    );
  }
  const inv = 1 / tm1M(p, c.oligoNm) + owczarzyCorrection(p, c);
  return 1 / inv - KELVIN - dmso;
}

export function primerTm(
  seq: string,
  c: SaltConditions = DEFAULT_SALT,
): number {
  return tmFromParams(nnParams(seq), c);
}

/**
 * Salt-adjusted entropy that reproduces the salt-corrected Tm
 * (ΔS_eff = ΔH/Tm − R·ln C_T/4). Used to evaluate ΔG(T) consistently with the
 * reported Tm when computing fraction bound at the annealing temperature.
 */
export function effectiveEntropy(p: DuplexParams, c: SaltConditions): number {
  const tmK = tmFromParams(p, c) + KELVIN;
  return (p.dH * 1000) / tmK - R * Math.log(ctTerm(p, c.oligoNm));
}

/** ΔG (kcal/mol) at temperature `tC` using the salt-adjusted entropy */
export function deltaG(p: DuplexParams, tC: number, c: SaltConditions): number {
  return p.dH - ((tC + KELVIN) * effectiveEntropy(p, c)) / 1000;
}

/**
 * Equilibrium fraction of template sites occupied by primer at temperature
 * `tC` when primer (concentration C) is in large excess over the template:
 * θ = K·C / (1 + K·C), K = exp(−ΔG/RT). Two-state model; assumes the
 * annealing step is long enough to reach equilibrium.
 */
export function fractionBound(
  p: DuplexParams,
  tC: number,
  c: SaltConditions,
  primerM: number,
): number {
  const dG = deltaG(p, tC, c) * 1000;
  const x = -dG / (R * (tC + KELVIN)) + Math.log(primerM);
  // logistic in log space avoids overflow
  return 1 / (1 + Math.exp(-x));
}
