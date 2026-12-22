// =============================================================================
// Cycle-by-cycle amplification model.
//
// Each cycle is three steps:
//   denaturation  products melt only if their most stable domain melts
//                 (template.ts); the polymerase loses activity (Taq t½ 40 min
//                 at 95 °C, 9 min at 97.5 °C; Lawyer et al. 1993 PCR Methods
//                 Appl 2:275).
//   annealing     primers compete with the complementary product strand and
//                 with template secondary structure for each site.
//   extension     a primed strand is finished if the polymerase covers the
//                 amplicon in the extension time, given its rate, processivity
//                 and pauses at template structure.
//
// Bookkeeping is per strand, per product (Mullis/Saiki-style accounting):
//   original template strand ──primer──▶ "long product" (one defined end)
//   long product ──other primer──▶ defined-length strand
//   defined-length strand ──primer──▶ defined-length strand (exponential)
// which gives the two-cycle lag before defined products appear.
//
// Per cycle, the probability that a denatured strand is copied is
//   p = capture(θ) · f_ext · f_comp · f_cap · f_Mg · q
// - θ: equilibrium fraction of priming sites occupied at the annealing
//   temperature of that cycle (touchdown schedules lower it stepwise), from
//   competing equilibria on the site:
//     θ = x / (1 + K_s + x),  x = K_p·[free primer]
//   K_p from the nearest-neighbour duplex (nn.ts); K_s = e^(−ΔG/RT) of
//   template secondary structure covering the site (template.ts); [free
//   primer] excludes primer folded into a hairpin.
// - capture(x) = 1 − exp(−k_cap · x · t_anneal): a bound primer is extended
//   (and so trapped) at rate k_cap. ASSUMED k_cap = 0.5 s⁻¹.
// - f_ext: chance the strand is finished in the extension time (plus the
//   ramp up from annealing, RAMP_C_PER_S). Time needed = L/v + W + pauses,
//   per-molecule rates ~ Normal(v, 0.3·v) (ASSUMED spread), W = rebinding
//   waits after the L/P dissociations, Gamma(L/P, τ), P = processivity,
//   τ = 0.25 s (ASSUMED). v is
//   slowed by low dNTP (Michaelis–Menten, ASSUMED Km = 15 µM per dNTP).
//   Inhibitors (the user's "activity remaining") remove active enzyme: they
//   scale the capacity and, through enzymeAvailability, per-cycle success,
//   but not the per-molecule rate.
// - f_comp: competition between primer and complementary product strand for
//   the same site, with second-order rate constants from Wetmur & Davidson
//   (1968) J Mol Biol 31:349, k ∝ √L per strand.
//   The product term is scaled by COMPETITION_SCALE = 0.5, set by
//   leave-one-dataset-out on four published dilution series (benchmarks.ts).
// - f_cap: polymerase capacity. One unit incorporates 10 nmol dNTP in 30 min
//   at 74 °C (the standard unit definition); we ASSUME the same turnover in a
//   PCR. Capacity falls with heat inactivation, with polymerase bound to
//   dsDNA product (Kainz 2000 Biochim Biophys Acta 1494:23; ASSUMED
//   half-inhibition at 20 ng/µL dsDNA) and with inhibitors.
// - f_Mg: free Mg2+, applied once as a factor on per-cycle success, is
//   recomputed every cycle from total Mg2+, remaining
//   dNTPs (K_a 3·10⁴ M⁻¹, Owczarzy 2008) and released pyrophosphate (one PPi
//   per nucleotide incorporated; K_a ASSUMED 1·10⁵ M⁻¹, i.e. tighter than
//   dNTP). Free Mg2+ also feeds back into primer Tm.
// - q: ASSUMED intrinsic per-cycle success 0.97.
// Primer and dNTP pools are depleted by every strand made.
//
// Primer dimers are seeded each cycle from 3'-overlapping primer pairs:
// seeds = n_primer · θ_dimer(Ta) · ε, ASSUMED ε = 1e-9, plus a one-off seed
// during reaction setup at 25 °C (ε = 1e-8) for non-hot-start enzymes.
// These rates are illustrative, not fitted.
// =============================================================================

import { freeMgTwoLigands, phi } from "./math";
import { separatedAt } from "./template";
import { AVOGADRO, BP_MASS } from "./sequence";
import {
  fractionBound,
  type DuplexParams,
  type SaltConditions,
} from "./thermo/nn";

export { phi };

export interface Polymerase {
  id: string;
  label: string;
  /** Extension rate at 70–80 °C, nt/s (see rateTemperatureFactor) */
  rateNtPerS: number;
  /** Mean nucleotides added per binding event */
  processivityNt: number;
  /** Half-life at 95 °C, minutes */
  halfLife95Min: number;
  /** Half-life at 97.5 °C, minutes (sets the temperature dependence) */
  halfLife975Min: number;
  hotStart: boolean;
  defaultUnitsPer50Ul: number;
  /** Errors per base per doubling (Potapov & Ong 2017 definition) */
  errorRate: number;
  errorRateNote: string;
  /** Template-switching (recombination) events per base per doubling */
  recombinationRate: number;
  /** Leaves a 3' A overhang (non-proofreading) */
  aOverhang: boolean;
  /** 3'→5' exonuclease (proofreading): edits mismatched primer 3' ends */
  proofreading: boolean;
  /**
   * 5'→3' exonuclease activity, needed to cleave hydrolysis probes (Holland
   * et al. 1991 PNAS 88:7276). Taq has it; Pfu and Pfu–Sso7d fusions do not.
   */
  fiveExo: boolean;
  notes: string;
}

export const POLYMERASES: Polymerase[] = [
  {
    id: "taq",
    label: "Taq",
    rateNtPerS: 60,
    processivityNt: 50,
    halfLife95Min: 40,
    halfLife975Min: 9,
    hotStart: false,
    defaultUnitsPer50Ul: 1.25,
    errorRate: 1.8e-4,
    errorRateNote:
      "1.8×10⁻⁴ total errors (1.5×10⁻⁴ substitutions) per base per doubling",
    recombinationRate: 1.1e-4,
    aOverhang: true,
    proofreading: false,
    fiveExo: true,
    notes:
      "Rate ≈ 60 nt/s: Innis et al. 1988. Half-life: Lawyer et al. 1993. Error and recombination rates: Potapov & Ong 2017. Processivity ASSUMED. 95 % of 1 kb strands finish in ~40 s, within the usual 30 s–1 min/kb guidance.",
  },
  {
    id: "pfu",
    label: "Pfu (proofreading)",
    rateNtPerS: 25,
    processivityNt: 20,
    halfLife95Min: 160,
    halfLife975Min: 36,
    hotStart: false,
    defaultUnitsPer50Ul: 1.25,
    errorRate: 5.1e-6,
    errorRateNote: "5.1×10⁻⁶ substitutions per base per doubling",
    recombinationRate: 1.1e-4,
    aOverhang: false,
    proofreading: true,
    fiveExo: false,
    notes:
      "Error rate: Potapov & Ong 2017. Rate ≈ 25 nt/s and processivity < 20 nt: Takagi et al. 1997 Appl Environ Microbiol 63:4504. Half-life ASSUMED (family-B archaeal enzymes are more thermostable than Taq). 95 % of 1 kb strands finish in ~1.5 min, within the usual 1–2 min/kb guidance. Recombination rate measured for Taq only.",
  },
  {
    id: "hifi",
    label: "High-fidelity (Pfu–Sso7d fusion type)",
    rateNtPerS: 80,
    processivityNt: 500,
    halfLife95Min: 160,
    halfLife975Min: 36,
    hotStart: false,
    defaultUnitsPer50Ul: 1,
    errorRate: 3.9e-6,
    errorRateNote:
      "3.9×10⁻⁶ substitutions per base per doubling (Phusion, the archetypal Pfu–Sso7d fusion)",
    recombinationRate: 1.1e-4,
    aOverhang: false,
    proofreading: true,
    fiveExo: false,
    notes:
      "Error rate: Potapov & Ong 2017. The Sso7d DNA-binding domain raises processivity (Wang et al. 2004 Nucleic Acids Res 32:1197); value ASSUMED. Rate ASSUMED 80 nt/s: 95 % of 1 kb strands finish in ~25 s, within the usual 15–30 s/kb guidance. Standard (not hot-start) formulation by default. Recombination rate measured for Taq only.",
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
  /**
   * Touchdown: start annealing at startC and lower it by stepC every
   * `everyCycles` cycles until annealC is reached (Don et al. 1991 Nucleic
   * Acids Res 19:4008).
   */
  touchdown?: { startC: number; stepC: number; everyCycles: number } | null;
}

/** Annealing temperature in cycle c (1-based), honouring a touchdown schedule */
export function annealAt(pr: Protocol, c: number): number {
  const td = pr.touchdown;
  if (!td || td.startC <= pr.annealC || td.stepC <= 0) return pr.annealC;
  const steps = Math.floor((c - 1) / Math.max(1, Math.round(td.everyCycles)));
  return Math.max(pr.annealC, td.startC - steps * td.stepC);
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
  /** Fraction of polymerase activity left by inhibitors in the sample (0–1) */
  inhibitorActivity?: number;
  /**
   * Calibration only: multiplies the per-strand success probability, to fit
   * an assay whose intrinsic efficiency differs from the model's (used by the
   * benchmarks against published curves). Default 1.
   */
  efficiencyScale?: number;
  /**
   * Calibration only: overrides COMPETITION_SCALE (product-strand
   * competition strength) for the benchmarks. Default COMPETITION_SCALE.
   */
  competitionScale?: number;
}

/** One way a strand can be primed: a duplex and a 3'-mismatch factor */
export interface Priming {
  primer: number;
  params: DuplexParams;
  extensionFactor: number;
  /**
   * Template structure at the site: 1/(1 + K_s), i.e. the fraction of time
   * the site would be open without primer. Competes with primer binding.
   */
  access?: number;
}

/** Template/amplicon features (template.ts); all default to "no effect" */
export interface AmpliconFeatures {
  /** Fraction of product duplexes that melt at the denaturation step */
  denature?: number;
  /**
   * ln K of strand association at the denaturation temperature (template.ts
   * denatureLogK): when given, the separated fraction is evaluated at the
   * product's concentration each cycle instead of the fixed `denature`
   */
  denatureLogK?: number;
  /** Site accessibility on product strands for primers A and B */
  accessA?: number;
  accessB?: number;
  /** Pause (s) while copying the strand primed by A / by B */
  pauseA?: number;
  pauseB?: number;
}

export interface AmpliconSpec extends AmpliconFeatures {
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
  /** Amplifiable template copies for this product (defaults to templateCopies) */
  templateCopies?: number;
  /**
   * "A": the template is single-stranded and only primer A can prime it
   * (first-strand cDNA after reverse transcription of a sense mRNA).
   */
  seedOnly?: "A";
}

export interface KineticsInput {
  /**
   * `unfolded`: fraction of each primer not held in a hairpin at the
   * annealing temperature (two-state, 1/(1 + e^(−ΔG_hairpin/RT))).
   */
  primers: {
    seq: string;
    params: DuplexParams;
    unfolded?: number;
    um?: number;
  }[];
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
  /** Pyrophosphate released so far, µM */
  ppiUm: number;
  /** Free Mg2+, mM */
  mgFreeMm: number;
  /** Polymerase capacity factor f_cap this cycle */
  capacity: number;
}

export interface AmpliconResult {
  id: string;
  copies: number;
  massNg: number;
  /** Mean per-cycle efficiency over the exponential phase (cycles 3–12) */
  earlyEfficiency: number;
  /** Per-cycle efficiency of the defined product (new strands / existing) */
  efficiencyByCycle: number[];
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
/**
 * Mean wait for a polymerase to rebind a dissociated primer–template, s.
 * ASSUMED: k_on ~1e8–1e9 M⁻¹s⁻¹ at ~10–20 nM enzyme gives 0.05–1 s.
 */
export const REBIND_S = 0.25;
export const DNTP_KM_UM = 15; // ASSUMED
export const MG_K_MM = 0.25; // ASSUMED
export const KA_MG_DNTP = 3e4; // M⁻¹, Owczarzy 2008
export const KA_MG_PPI = 1e5; // M⁻¹, ASSUMED
const MG_REF_MM = 0.7; // free Mg at 1.5 mM Mg, 0.8 mM dNTP
export const UNIT_NT_PER_S = (10e-9 * AVOGADRO) / 1800; // unit definition
export const INHIBITION_NG_UL = 20; // ASSUMED
export const DIMER_EPS = 1e-9; // ASSUMED
/**
 * Strength of product re-annealing relative to the Wetmur–Davidson rate
 * ratio in f_comp. 1 = the raw ratio. Set by the dilution benchmark
 * (tests/pcr/qpcrBench.ts, leave-one-dataset-out); see benchmarks.ts.
 */
export const COMPETITION_SCALE = 0.5;
export const DIMER_SETUP_EPS = 1e-8; // ASSUMED
/** SYBR-style detection threshold, ng/µL dsDNA (ASSUMED; instrument-specific) */
export const THRESHOLD_NG_UL = 1;
const NT_MASS = 330; // g/mol per nucleotide (single-stranded)

/**
 * Fraction of strands of `length` completed in `seconds` at mean rate v,
 * with processivity P (nt per binding, Infinity = fully processive) and a
 * fixed pause (s) at template structure.
 *
 * Time needed = L/v_m + W + pause, where v_m ~ Normal(v, RATE_CV·v) is the
 * per-molecule rate and W the total wait for the polymerase to rebind after
 * each of the L/P dissociations: a sum of exponential waits with mean
 * REBIND_S, i.e. Gamma(L/P, REBIND_S). Both spreads make completion fall
 * off gradually with length instead of at a cliff.
 */
export function extensionCompletion(
  length: number,
  seconds: number,
  v: number,
  processivity = Infinity,
  pause = 0,
): number {
  const t = seconds - pause;
  if (t <= 0 || v <= 0) return 0;
  const k = length / processivity;
  // fully processive: closed form
  if (!(k > 0)) return phi((v - length / t) / (PARAMS.rateCv * v));
  // integrate over the per-molecule rate (midpoint rule on z ∈ [−5, 5])
  const dz = 0.05;
  let sum = 0;
  let norm = 0;
  for (let z = -5 + dz / 2; z < 5; z += dz) {
    const w = Math.exp(-0.5 * z * z);
    norm += w;
    const vm = v * (1 + PARAMS.rateCv * z);
    if (vm <= 0) continue;
    const left = t - length / vm;
    if (left > 0) sum += w * gammaCdf(left, k, PARAMS.rebindS);
  }
  return sum / norm;
}

/**
 * CDF of Gamma(shape k, scale θ) at x, Wilson–Hilferty approximation
 * (accurate to ~1e-3 for k ≥ 1, adequate for the smaller shapes here)
 */
function gammaCdf(x: number, k: number, theta: number): number {
  if (x <= 0) return 0;
  const c = 1 / (9 * k);
  return phi((Math.cbrt(x / (k * theta)) - (1 - c)) / Math.sqrt(c));
}

/** Shortest extension time (s) giving at least `target` completion */
export function extensionTimeFor(
  target: number,
  length: number,
  v: number,
  processivity = Infinity,
  pause = 0,
): number {
  let lo = 0;
  let hi = 1;
  while (extensionCompletion(length, hi, v, processivity, pause) < target) {
    hi *= 2;
    if (hi > 1e5) return Infinity;
  }
  for (let i = 0; i < 40; i++) {
    const mid = (lo + hi) / 2;
    if (extensionCompletion(length, mid, v, processivity, pause) < target)
      lo = mid;
    else hi = mid;
  }
  return hi;
}

/**
 * Extension during the ramp from annealing to extension temperature, as
 * equivalent seconds at the extension rate. Block ramp ASSUMED 3 °C/s.
 */
export const RAMP_C_PER_S = 3;

export function rampCredit(annealC: number, extendC: number): number {
  if (extendC <= annealC) return 0;
  const n = 16;
  let f = 0;
  for (let i = 0; i < n; i++)
    f += rateTemperatureFactor(annealC + ((i + 0.5) / n) * (extendC - annealC));
  return (
    ((extendC - annealC) / PARAMS.rampCPerS) *
    (f / n / rateTemperatureFactor(extendC))
  );
}

/**
 * Taq extension rate vs temperature, Innis et al. (1988) PNAS 85:9436:
 * ~60 nt/s at 70 °C, 24 at 55 °C, 1.5 at 37 °C, 0.25 at 22 °C. Log-linear
 * interpolation between those points, flat above 70 °C (they report > 60
 * nt/s up to ~80 °C). Returned relative to 70 °C. ASSUMED to have the same
 * shape for the other enzymes.
 */
const INNIS: [number, number][] = [
  [22, 0.25],
  [37, 1.5],
  [55, 24],
  [70, 60],
];
export function rateTemperatureFactor(tC: number): number {
  if (tC >= 70) return 1;
  if (tC <= 22) return INNIS[0]![1] / 60;
  for (let i = 1; i < INNIS.length; i++) {
    const [t1, r1] = INNIS[i]!;
    const [t0, r0] = INNIS[i - 1]!;
    if (tC <= t1) {
      const f = (tC - t0) / (t1 - t0);
      return Math.exp(Math.log(r0) + f * (Math.log(r1) - Math.log(r0))) / 60;
    }
  }
  return 1;
}

/** Polymerase extension rate at temperature tC, nt/s */
export function rateAt(pol: Polymerase, tC: number): number {
  return pol.rateNtPerS * rateTemperatureFactor(tC);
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
    Math.exp(
      -PARAMS.kCapture * fractionBound(params, tC, salt, primerM) * annealS,
    )
  );
}

/**
 * Primer occupancy when template structure competes for the site.
 * θ0 = x/(1 + x) without structure; with structure θ = x/(1 + K_s + x),
 * where 1 + K_s = 1/open.
 */
export function competitiveTheta(theta0: number, open = 1): number {
  if (open >= 1) return theta0;
  if (theta0 >= 1) return 1;
  const x = theta0 / (1 - theta0);
  return x / (x + 1 / Math.max(open, 1e-12));
}

/**
 * Inhibitors (heparin, humic acid, IgG, …) mostly bind or inactivate the
 * polymerase rather than slow each molecule. With enzyme normally in excess,
 * the chance a primed site gets an active enzyme in time saturates:
 * f(a) = (1 + K)·a/(a + K), f(1) = 1. ASSUMED K = 0.05, which gives
 * gradual Cq shifts. Fewer active enzymes also lower the capacity, which
 * scales with the activity too (benchmarks.ts INHIBITOR_SHIFTS quotes both).
 */
export const ENZYME_EXCESS_K = 0.05;
export function enzymeAvailability(activity: number): number {
  const a = Math.min(1, Math.max(0, activity));
  return ((1 + PARAMS.enzymeExcessK) * a) / (a + PARAMS.enzymeExcessK);
}

/** Saturating dependence of polymerase activity on free Mg2+, 1 at the reference */
export function mgActivity(mgFreeMm: number): number {
  return Math.min(
    1,
    mgFreeMm /
      (mgFreeMm + PARAMS.mgKMm) /
      (MG_REF_MM / (MG_REF_MM + PARAMS.mgKMm)),
  );
}

/** Wetmur & Davidson 1968: per-strand hybridisation rate constant ∝ √L */
const hybridRate = (length: number) => Math.sqrt(length);

/**
 * The assumed and calibrated constants above, as read by the model. Only the
 * sensitivity analysis changes them (withParams); everything else sees the
 * defaults.
 */
export const DEFAULT_PARAMS = {
  kCapture: K_CAPTURE,
  qIntrinsic: Q_INTRINSIC,
  rateCv: RATE_CV,
  rebindS: REBIND_S,
  dntpKmUm: DNTP_KM_UM,
  mgKMm: MG_K_MM,
  kaMgPpi: KA_MG_PPI,
  inhibitionNgUl: INHIBITION_NG_UL,
  dimerEps: DIMER_EPS,
  dimerSetupEps: DIMER_SETUP_EPS,
  competitionScale: COMPETITION_SCALE,
  enzymeExcessK: ENZYME_EXCESS_K,
  rampCPerS: RAMP_C_PER_S,
};
export type ModelParams = typeof DEFAULT_PARAMS;
const PARAMS: ModelParams = { ...DEFAULT_PARAMS };

/** Run fn with some parameters overridden, then restore the defaults */
export function withParams<T>(overrides: Partial<ModelParams>, fn: () => T): T {
  const saved = { ...PARAMS };
  Object.assign(PARAMS, overrides);
  try {
    return fn();
  } finally {
    Object.assign(PARAMS, saved);
  }
}

export function simulateAmplification(input: KineticsInput): KineticsResult {
  const { reaction: rx, protocol: pr, amplicons } = input;
  const pol = rx.polymerase;
  const V = rx.volumeUl * 1e-6; // L
  const toM = (n: number) => n / (V * AVOGADRO);
  // Each primer may have its own concentration (primer-limited multiplex)
  const nPrimer0 = input.primers.map(
    (x) => (x.um ?? rx.primerUm) * 1e-6 * V * AVOGADRO,
  );
  const primers = [...nPrimer0];
  const dntp0 = 4 * rx.dntpUm * 1e-6 * V * AVOGADRO; // nucleotides
  let dntp = dntp0;
  let ppi = 0; // molecules
  let activity = 1;
  const inhib = Math.min(1, Math.max(0, rx.inhibitorActivity ?? 1));
  const kInact = inactivationRate(pol, pr.denatureC);
  activity *= Math.exp(-kInact * (pr.initialDenatureS / 60));

  const n = amplicons.length;
  const strands = new Array<number>(n).fill(0); // defined-length strands
  const longA = new Array<number>(n).fill(0); // long products made by primer A
  const longB = new Array<number>(n).fill(0);
  const T0 = input.templateCopies;
  let anneal = pr.annealC;
  const dntpRef = 200 / (PARAMS.dntpKmUm + 200);

  const freeMgMm = () =>
    freeMgTwoLigands(
      rx.mgMm / 1000,
      toM(dntp),
      KA_MG_DNTP,
      toM(ppi),
      PARAMS.kaMgPpi,
    ) * 1000;
  let mgFree = freeMgMm();
  // free Mg2+ for the Owczarzy/equilibrium paths; chelator total (remaining
  // dNTP + pyrophosphate, mM) for Primer3's subtraction
  const chelatorMm = () => ((dntp + ppi) / (V * AVOGADRO)) * 1000;
  let salt: SaltConditions = {
    ...input.salt,
    mgFreeMm: mgFree,
    dntpMm: chelatorMm(),
  };

  const capture = (x: number) =>
    1 - Math.exp(-PARAMS.kCapture * x * pr.annealS);
  // Competing equilibria on a site: primer (x = K·[free primer]) vs template
  // structure (K_s = 1/open − 1). Primer folded into a hairpin is not free.
  const thetaAt = (
    p: DuplexParams,
    primerIdx: number,
    tC: number,
    open = 1,
  ) => {
    const freePrimer =
      toM(primers[primerIdx]!) * (input.primers[primerIdx]!.unfolded ?? 1);
    const t = fractionBound(p, tC, salt, Math.max(freePrimer, 1e-15));
    return competitiveTheta(t, open);
  };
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
        PARAMS.dimerSetupEps;
    });
  }

  const cycles: CycleState[] = [];
  const effLog: number[][] = amplicons.map(() => []);
  const completion0: number[] = [];
  let lastCap = 1;
  const record = (cycle: number) => {
    let bp = 0;
    const copies = strands.map((s) => s / 2);
    copies.forEach((c, i) => (bp += c * amplicons[i]!.length));
    cycles.push({
      cycle,
      copies,
      signal: (bp * BP_MASS * 1e9) / AVOGADRO / rx.volumeUl,
      primerFraction: primers.map((p, j) =>
        nPrimer0[j]! > 0 ? p / nPrimer0[j]! : 0,
      ),
      dntpFraction: dntp / dntp0,
      enzymeActivity: activity,
      ppiUm: toM(ppi) * 1e6,
      mgFreeMm: mgFree,
      capacity: lastCap,
    });
  };
  record(0);

  for (let c = 1; c <= pr.cycles; c++) {
    // ---- Denaturation: heat inactivation of the polymerase ----------------------
    activity *= Math.exp(-kInact * (pr.denatureS / 60));

    anneal = annealAt(pr, c);
    const ramp = rampCredit(anneal, pr.extendC);

    // ---- Chemistry state this cycle -------------------------------------------
    mgFree = freeMgMm();
    salt = { ...input.salt, mgFreeMm: mgFree, dntpMm: chelatorMm() };
    const mgFactor = mgActivity(mgFree);
    const dntpEach = (dntp / 4 / (V * AVOGADRO)) * 1e6; // µM
    const v =
      rateAt(pol, pr.extendC) *
      (dntpEach / (PARAMS.dntpKmUm + dntpEach) / dntpRef);

    // Product dsDNA inhibits the polymerase (ng/µL, products + template)
    let dsBp = T0 * input.templateLength;
    strands.forEach((s, i) => (dsBp += (s / 2) * amplicons[i]!.length));
    const dsNgUl = (dsBp * BP_MASS * 1e9) / AVOGADRO / rx.volumeUl;
    const free = 1 / (1 + dsNgUl / PARAMS.inhibitionNgUl);
    const capacityNt =
      rx.units * UNIT_NT_PER_S * pr.extendS * activity * free * inhib;

    // ---- Annealing + extension probabilities, before the capacity limit -------
    const pA = new Array<number>(n).fill(0);
    const pB = new Array<number>(n).fill(0);
    const seedA = new Array<number>(n).fill(0);
    const seedB = new Array<number>(n).fill(0);
    const newDefined = new Array<number>(n).fill(0);
    let demandNt = 0;

    amplicons.forEach((a, i) => {
      const den =
        a.denatureLogK != null
          ? separatedAt(a.denatureLogK, toM(Math.max(strands[i]!, 1) / 2))
          : (a.denature ?? 1);
      const ext = (pause: number | undefined) =>
        extensionCompletion(
          a.length,
          pr.extendS + ramp,
          v,
          pol.processivityNt,
          pause ?? 0,
        );
      const fExtA = ext(a.pauseA);
      const fExtB = ext(a.pauseB);
      if (c === 1) completion0[i] = (fExtA + fExtB) / 2;
      // Complementary strand concentration competes with primers
      const compl =
        toM(strands[i]! / 2) *
        hybridRate(a.length) *
        (rx.competitionScale ?? PARAMS.competitionScale);
      const fComp = (primerIdx: number) => {
        const P =
          toM(primers[primerIdx]!) *
          hybridRate(input.primers[primerIdx]!.seq.length);
        return P / (P + compl || 1);
      };
      // free Mg2+ enters once, as a factor on per-cycle success (Mg2+
      // titrations show up as efficiency and Cq shifts); not also on v or
      // the capacity
      const common =
        Math.min(1, PARAMS.qIntrinsic * (rx.efficiencyScale ?? 1)) *
        mgFactor *
        enzymeAvailability(inhib);
      const thA = thetaAt(
        input.primers[a.primerA]!.params,
        a.primerA,
        anneal,
        a.accessA,
      );
      const thB = thetaAt(
        input.primers[a.primerB]!.params,
        a.primerB,
        anneal,
        a.accessB,
      );
      pA[i] = den * capture(thA) * fExtA * fComp(a.primerA) * common;
      pB[i] = den * capture(thB) * fExtB * fComp(a.primerB) * common;

      if (a.siteA && a.siteB) {
        const T = a.templateCopies ?? T0;
        const sA =
          capture(thetaAt(a.siteA.params, a.primerA, anneal, a.siteA.access)) *
          a.siteA.extensionFactor;
        const sB =
          capture(thetaAt(a.siteB.params, a.primerB, anneal, a.siteB.access)) *
          a.siteB.extensionFactor;
        // New long products from the original template strands; they are
        // only useful once extended across the amplicon
        seedA[i] = T * den * sA * fExtA * common;
        seedB[i] = a.seedOnly === "A" ? 0 : T * den * sB * fExtB * common;
        // Long products primed at the opposite site give defined-length strands
        newDefined[i] =
          den * (longA[i]! * sB * fExtB + longB[i]! * sA * fExtA) * common;
      } else if (a.dimer) {
        // de-novo dimers need the same active enzyme and Mg2+ as any strand
        newDefined[i] =
          primers[a.primerA]! *
          thetaDimer(a.dimer, a.primerB, anneal) *
          PARAMS.dimerEps *
          common;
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
    lastCap = fCap;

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
      effLog[i]!.push(before > 0 ? (m.fromA * sA + m.fromB * sB) / before : 0);
      primers[a.primerA]! -= m.fromA * sA + (m.seeded * Math.min(sA, sB)) / 2;
      primers[a.primerB]! -= m.fromB * sB + (m.seeded * Math.min(sA, sB)) / 2;
      const nt = add * a.length;
      dntp -= nt;
      ppi += nt;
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
      const early = effLog[i]!.slice(2, 12).filter((e) => e > 0);
      return {
        id: a.id,
        copies,
        massNg: (copies * a.length * BP_MASS * 1e9) / AVOGADRO,
        earlyEfficiency: early.length
          ? early.reduce((x, y) => x + y, 0) / early.length
          : 0,
        efficiencyByCycle: effLog[i]!,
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
