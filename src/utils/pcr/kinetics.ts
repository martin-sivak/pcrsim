// =============================================================================
// Cycle-by-cycle amplification model.
//
// Bookkeeping is per strand, per product (Mullis/Saiki-style accounting):
//   original template strand ──primer──▶ "long product" (one defined end)
//   long product ──other primer──▶ defined-length strand
//   defined-length strand ──primer──▶ defined-length strand (exponential)
// which gives the two-cycle lag before defined products appear.
//
// Per cycle, the probability that a strand is copied is
//   p = capture(θ) · f_ext · f_comp · f_cap · q
// - θ: equilibrium fraction of priming sites occupied at the annealing
//   temperature (two-state nearest-neighbour model, nn.ts), times the
//   fraction of primer not folded into a hairpin at that temperature.
// - capture(θ) = 1 − exp(−k_cap · θ · t_anneal): a bound primer is extended
//   (and so trapped) at rate k_cap. ASSUMED k_cap = 0.5 s⁻¹. This makes
//   priming tolerant of annealing a few °C above Tm, as seen in practice.
// - f_ext: probability that extension reaches the end of the amplicon in the
//   extension time, with per-molecule rates ~ Normal(v, 0.3·v).
//   v: Taq ≈ 60 nt/s at 70–80 °C (Innis et al. 1988 PNAS 85:9436), scaled by
//   dNTP (Michaelis–Menten, ASSUMED Km = 15 µM per dNTP) and free Mg2+
//   (ASSUMED saturating form, K = 0.25 mM). Free Mg2+ also scales the chance
//   that a primed strand is extended at all (ASSUMED: same factor).
// - f_comp: competition between primer and complementary product strand for
//   the same site, with second-order rate constants from Wetmur & Davidson
//   (1968) J Mol Biol 31:349, k ∝ √L per strand.
// - f_cap: polymerase capacity. One unit incorporates 10 nmol dNTP in 30 min
//   at 74 °C (the standard unit definition); we ASSUME the same turnover in a
//   PCR. Capacity falls with thermal inactivation (Taq t½ 40 min at 95 °C,
//   9 min at 97.5 °C; Lawyer et al. 1993 PCR Methods Appl 2:275) and with
//   polymerase binding to dsDNA product (Kainz 2000 Biochim Biophys Acta
//   1494:23; ASSUMED half-inhibition at 20 ng/µL dsDNA).
// - q: ASSUMED intrinsic per-cycle success 0.97 (no reaction is perfect).
// Primer and dNTP pools are depleted by every strand made.
//
// Primer dimers are seeded each cycle from 3'-overlapping primer pairs:
// seeds = n_primer · θ_dimer(Ta) · ε, ASSUMED ε = 1e-7, plus a one-off seed
// during reaction setup at 25 °C (ε = 1e-5) for non-hot-start enzymes.
// These rates are illustrative, not fitted.
// =============================================================================

import { AVOGADRO, BP_MASS } from "./sequence";
import {
  fractionBound,
  freeMg,
  type DuplexParams,
  type SaltConditions,
} from "./thermo/nn";

export interface Polymerase {
  id: string;
  label: string;
  /** Extension rate at the extension temperature, nt/s */
  rateNtPerS: number;
  /** Half-life at 95 °C, minutes */
  halfLife95Min: number;
  /** Half-life at 97.5 °C, minutes (sets the temperature dependence) */
  halfLife975Min: number;
  hotStart: boolean;
  defaultUnitsPer50Ul: number;
  notes: string;
}

export const POLYMERASES: Polymerase[] = [
  {
    id: "taq",
    label: "Taq",
    rateNtPerS: 60,
    halfLife95Min: 40,
    halfLife975Min: 9,
    hotStart: false,
    defaultUnitsPer50Ul: 1.25,
    notes: "Rate: Innis et al. 1988. Half-life: Lawyer et al. 1993.",
  },
  {
    id: "hifi",
    label: "High-fidelity (Pfu–Sso7d fusion type)",
    rateNtPerS: 60,
    halfLife95Min: 160,
    halfLife975Min: 36,
    hotStart: true,
    defaultUnitsPer50Ul: 1,
    notes:
      "ASSUMED: rate as Taq; archaeal family-B polymerases are more thermostable, taken here as 4× Taq's half-life. Fidelity is modelled in phase 3.",
  },
];

export interface Protocol {
  initialDenatureS: number;
  denatureC: number;
  denatureS: number;
  annealC: number;
  annealS: number;
  extendC: number;
  extendS: number;
  cycles: number;
}

export interface Reaction {
  volumeUl: number;
  /** Each primer, µM */
  primerUm: number;
  /** Each dNTP, µM */
  dntpUm: number;
  mgMm: number;
  monovalentMm: number;
  units: number;
  polymerase: Polymerase;
  hotStart: boolean;
}

/** One way a strand can be primed: a duplex and a 3'-mismatch factor */
export interface Priming {
  primer: number;
  params: DuplexParams;
  extensionFactor: number;
}

export interface AmpliconSpec {
  id: string;
  kind: "target" | "off-target" | "primer-dimer";
  length: number;
  /** Primer that defines the left end and primer that defines the right end */
  primerA: number;
  primerB: number;
  /** Template sites used to seed the product (null for primer dimers) */
  siteA: Priming | null;
  siteB: Priming | null;
  /** For primer dimers: duplex of the 3'-overlapping primers */
  dimer?: DuplexParams;
}

export interface KineticsInput {
  /**
   * `unfolded`: fraction of each primer not held in a hairpin at the
   * annealing temperature (two-state, 1/(1 + e^(−ΔG_hairpin/RT))).
   */
  primers: { seq: string; params: DuplexParams; unfolded?: number }[];
  amplicons: AmpliconSpec[];
  templateCopies: number;
  /** Length of the template molecule, for dsDNA mass (inhibition) */
  templateLength: number;
  reaction: Reaction;
  protocol: Protocol;
  salt: SaltConditions;
}

export interface CycleState {
  cycle: number;
  /** dsDNA equivalents per amplicon (defined-length strands / 2) */
  copies: number[];
  /** Product dsDNA, ng/µL (SYBR-like signal, template excluded) */
  signal: number;
  primerFraction: number[];
  dntpFraction: number;
  enzymeActivity: number;
}

export interface AmpliconResult {
  id: string;
  copies: number;
  massNg: number;
  /** Mean per-cycle efficiency over the exponential phase (cycles 3–12) */
  earlyEfficiency: number;
  /** Fraction of strands fully extended at the start of the run */
  extensionCompletion: number;
}

export interface KineticsResult {
  cycles: CycleState[];
  amplicons: AmpliconResult[];
  /** Detection threshold, ng/µL */
  threshold: number;
  /** Cycle where total product signal crosses the threshold (null if never) */
  ct: number | null;
  /** Remaining primer mass per primer, ng */
  primerMassNg: number[];
}

// ---- Constants ----------------------------------------------------------------
export const K_CAPTURE = 0.5; // s⁻¹, ASSUMED
export const Q_INTRINSIC = 0.97; // ASSUMED
export const RATE_CV = 0.3; // ASSUMED spread of per-molecule extension rates
export const DNTP_KM_UM = 15; // ASSUMED
export const MG_K_MM = 0.25; // ASSUMED
const MG_REF_MM = 0.7; // free Mg at 1.5 mM Mg, 0.8 mM dNTP
export const UNIT_NT_PER_S = (10e-9 * AVOGADRO) / 1800; // unit definition
export const INHIBITION_NG_UL = 20; // ASSUMED
export const DIMER_EPS = 1e-7; // ASSUMED
export const DIMER_SETUP_EPS = 1e-5; // ASSUMED
/** SYBR-style detection threshold, ng/µL dsDNA (ASSUMED; instrument-specific) */
export const THRESHOLD_NG_UL = 1;
const NT_MASS = 330; // g/mol per nucleotide (single-stranded)

/** Standard normal CDF (Abramowitz & Stegun 7.1.26, |error| < 1.5e-7) */
export function phi(x: number): number {
  const t = 1 / (1 + (0.3275911 * Math.abs(x)) / Math.SQRT2);
  const y =
    1 -
    ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) *
      t +
      0.254829592) *
      t *
      Math.exp(-(x * x) / 2);
  return x >= 0 ? (1 + y) / 2 : (1 - y) / 2;
}

/** Fraction of strands of `length` completed in `seconds` at mean rate v */
export function extensionCompletion(
  length: number,
  seconds: number,
  v: number,
): number {
  if (seconds <= 0 || v <= 0) return 0;
  const needed = length / seconds;
  return phi((v - needed) / (RATE_CV * v));
}

/** First-order inactivation rate (min⁻¹) at temperature T, log-linear between the two half-lives */
export function inactivationRate(pol: Polymerase, tC: number): number {
  const slope = Math.log(pol.halfLife95Min / pol.halfLife975Min) / 2.5;
  const halfLife = pol.halfLife95Min * Math.exp(-slope * (tC - 95));
  return Math.LN2 / halfLife;
}

/** Probability that a site is primed and the primer captured by the polymerase */
export function primingProbability(
  params: DuplexParams,
  tC: number,
  salt: SaltConditions,
  primerM: number,
  annealS: number,
): number {
  return (
    1 -
    Math.exp(-K_CAPTURE * fractionBound(params, tC, salt, primerM) * annealS)
  );
}

/** Wetmur & Davidson 1968: per-strand hybridisation rate constant ∝ √L */
const hybridRate = (length: number) => Math.sqrt(length);

export function simulateAmplification(input: KineticsInput): KineticsResult {
  const { reaction: rx, protocol: pr, salt, amplicons } = input;
  const V = rx.volumeUl * 1e-6; // L
  const toM = (n: number) => n / (V * AVOGADRO);
  const nPrimer0 = rx.primerUm * 1e-6 * V * AVOGADRO;
  const primers = input.primers.map(() => nPrimer0);
  const dntp0 = 4 * rx.dntpUm * 1e-6 * V * AVOGADRO; // nucleotides
  let dntp = dntp0;
  let activity = 1;
  const kInact = inactivationRate(rx.polymerase, pr.denatureC);
  activity *= Math.exp(-kInact * (pr.initialDenatureS / 60));

  const n = amplicons.length;
  const strands = new Array<number>(n).fill(0); // defined-length strands
  const longA = new Array<number>(n).fill(0); // long products made by primer A
  const longB = new Array<number>(n).fill(0);
  const T0 = input.templateCopies;
  const anneal = pr.annealC;

  const mgFree = freeMg(rx.mgMm / 1000, (4 * rx.dntpUm) / 1e6) * 1000;
  const mgFactor = Math.min(
    1,
    mgFree / (mgFree + MG_K_MM) / (MG_REF_MM / (MG_REF_MM + MG_K_MM)),
  );
  const dntpRef = 200 / (DNTP_KM_UM + 200);

  const capture = (theta: number) =>
    1 - Math.exp(-K_CAPTURE * theta * pr.annealS);
  // Primers folded into a hairpin cannot bind template (competing equilibria)
  const thetaAt = (p: DuplexParams, primerIdx: number, tC: number) =>
    fractionBound(p, tC, salt, Math.max(toM(primers[primerIdx]!), 1e-15)) *
    (input.primers[primerIdx]!.unfolded ?? 1);
  // Fraction of primer A held in a 3'-overlapping dimer with primer B (B in excess)
  const thetaDimer = (p: DuplexParams, partner: number, tC: number) =>
    fractionBound(p, tC, salt, Math.max(toM(primers[partner]!), 1e-15));

  // One-off dimer seeding during setup for non-hot-start enzymes
  if (!rx.hotStart) {
    amplicons.forEach((a, i) => {
      if (a.kind !== "primer-dimer" || !a.dimer) return;
      strands[i] +=
        primers[a.primerA]! *
        thetaDimer(a.dimer, a.primerB, 25) *
        DIMER_SETUP_EPS;
    });
  }

  const cycles: CycleState[] = [];
  const effLog: number[][] = amplicons.map(() => []);
  const completion0: number[] = [];
  const record = (cycle: number) => {
    let bp = 0;
    const copies = strands.map((s) => s / 2);
    copies.forEach((c, i) => (bp += c * amplicons[i]!.length));
    cycles.push({
      cycle,
      copies,
      signal: (bp * BP_MASS * 1e9) / AVOGADRO / rx.volumeUl,
      primerFraction: primers.map((p) => p / nPrimer0),
      dntpFraction: dntp / dntp0,
      enzymeActivity: activity,
    });
  };
  record(0);

  for (let c = 1; c <= pr.cycles; c++) {
    activity *= Math.exp(-kInact * (pr.denatureS / 60));

    const dntpEach = (dntp / 4 / (V * AVOGADRO)) * 1e6; // µM
    const v =
      rx.polymerase.rateNtPerS *
      (dntpEach / (DNTP_KM_UM + dntpEach) / dntpRef) *
      mgFactor;

    // Product dsDNA inhibits the polymerase (ng/µL, products + template)
    let dsBp = T0 * input.templateLength;
    strands.forEach((s, i) => (dsBp += (s / 2) * amplicons[i]!.length));
    const dsNgUl = (dsBp * BP_MASS * 1e9) / AVOGADRO / rx.volumeUl;
    const free = 1 / (1 + dsNgUl / INHIBITION_NG_UL);
    const capacityNt =
      rx.units * UNIT_NT_PER_S * pr.extendS * activity * free * mgFactor;

    // Per-strand priming probabilities before the capacity limit
    const pA = new Array<number>(n).fill(0);
    const pB = new Array<number>(n).fill(0);
    const seedA = new Array<number>(n).fill(0);
    const seedB = new Array<number>(n).fill(0);
    const newDefined = new Array<number>(n).fill(0);
    let demandNt = 0;

    amplicons.forEach((a, i) => {
      const fExt = extensionCompletion(a.length, pr.extendS, v);
      if (c === 1) completion0[i] = fExt;
      // Complementary strand concentration competes with primers
      const compl = toM(strands[i]! / 2) * hybridRate(a.length);
      const fComp = (primerIdx: number) => {
        const P =
          toM(primers[primerIdx]!) *
          hybridRate(input.primers[primerIdx]!.seq.length);
        return P / (P + compl || 1);
      };
      const perfectA = capture(
        thetaAt(input.primers[a.primerA]!.params, a.primerA, anneal),
      );
      const perfectB = capture(
        thetaAt(input.primers[a.primerB]!.params, a.primerB, anneal),
      );
      pA[i] = perfectA * fExt * fComp(a.primerA) * Q_INTRINSIC * mgFactor;
      pB[i] = perfectB * fExt * fComp(a.primerB) * Q_INTRINSIC * mgFactor;

      if (a.siteA && a.siteB) {
        const sA =
          capture(thetaAt(a.siteA.params, a.primerA, anneal)) *
          a.siteA.extensionFactor;
        const sB =
          capture(thetaAt(a.siteB.params, a.primerB, anneal)) *
          a.siteB.extensionFactor;
        // New long products from the original template strands
        seedA[i] = T0 * sA * Q_INTRINSIC * mgFactor;
        seedB[i] = T0 * sB * Q_INTRINSIC * mgFactor;
        // Long products primed at the opposite site give defined-length strands
        newDefined[i] =
          (longA[i]! * sB + longB[i]! * sA) * fExt * Q_INTRINSIC * mgFactor;
      } else if (a.dimer) {
        newDefined[i] =
          primers[a.primerA]! *
          thetaDimer(a.dimer, a.primerB, anneal) *
          DIMER_EPS;
      }
      const newStrands = (strands[i]! / 2) * (pA[i]! + pB[i]!) + newDefined[i]!;
      demandNt += newStrands * a.length;
    });

    // Shared polymerase capacity: smooth saturation, → 1 when demand ≪ capacity
    const fCap =
      demandNt > 0 && capacityNt > 0
        ? (capacityNt / demandNt) * (1 - Math.exp(-demandNt / capacityNt))
        : capacityNt > 0
          ? 1
          : 0;

    // Proposed consumption, then scale to available primers and dNTPs
    const made = amplicons.map((a, i) => {
      const half = strands[i]! / 2;
      return {
        fromA: (half * pA[i]! + (a.dimer ? newDefined[i]! : 0)) * fCap,
        fromB: half * pB[i]! * fCap,
        seeded: a.dimer ? 0 : newDefined[i]! * fCap,
      };
    });
    const usePrimer = primers.map(() => 0);
    let useNt = 0;
    made.forEach((m, i) => {
      const a = amplicons[i]!;
      usePrimer[a.primerA]! += m.fromA + m.seeded / 2;
      usePrimer[a.primerB]! += m.fromB + m.seeded / 2;
      useNt += (m.fromA + m.fromB + m.seeded) * a.length;
    });
    const primerScale = primers.map((p, j) =>
      usePrimer[j]! > p ? p / usePrimer[j]! : 1,
    );
    const ntScale = useNt > dntp ? dntp / useNt : 1;

    made.forEach((m, i) => {
      const a = amplicons[i]!;
      const sA = Math.min(primerScale[a.primerA]!, ntScale);
      const sB = Math.min(primerScale[a.primerB]!, ntScale);
      const add = m.fromA * sA + m.fromB * sB + m.seeded * Math.min(sA, sB);
      const before = strands[i]!;
      strands[i] = before + add;
      if (before > 0) effLog[i]!.push((m.fromA * sA + m.fromB * sB) / before);
      primers[a.primerA]! -= m.fromA * sA + (m.seeded * Math.min(sA, sB)) / 2;
      primers[a.primerB]! -= m.fromB * sB + (m.seeded * Math.min(sA, sB)) / 2;
      dntp -=
        (m.fromA * sA + m.fromB * sB + m.seeded * Math.min(sA, sB)) * a.length;
      longA[i]! += seedA[i]! * fCap;
      longB[i]! += seedB[i]! * fCap;
    });
    primers.forEach((p, j) => (primers[j] = Math.max(0, p)));
    dntp = Math.max(0, dntp);
    record(c);
  }

  // Threshold crossing, interpolated in log space
  let ct: number | null = null;
  for (let k = 1; k < cycles.length; k++) {
    const a = cycles[k - 1]!.signal;
    const b = cycles[k]!.signal;
    if (b >= THRESHOLD_NG_UL && a < THRESHOLD_NG_UL) {
      ct =
        a > 0
          ? k -
            1 +
            (Math.log(THRESHOLD_NG_UL) - Math.log(a)) /
              (Math.log(b) - Math.log(a))
          : k;
      break;
    }
  }

  return {
    cycles,
    amplicons: amplicons.map((a, i) => {
      const copies = strands[i]! / 2;
      const early = effLog[i]!.slice(2, 12);
      return {
        id: a.id,
        copies,
        massNg: (copies * a.length * BP_MASS * 1e9) / AVOGADRO,
        earlyEfficiency: early.length
          ? early.reduce((x, y) => x + y, 0) / early.length
          : 0,
        extensionCompletion: completion0[i] ?? 0,
      };
    }),
    threshold: THRESHOLD_NG_UL,
    ct,
    primerMassNg: primers.map(
      (p, j) => (p * input.primers[j]!.seq.length * NT_MASS * 1e9) / AVOGADRO,
    ),
  };
}
