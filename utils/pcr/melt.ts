// =============================================================================
// Melting curves of PCR products (SYBR-style dissociation curves).
//
// Model: one-dimensional Ising / zipper model of a duplex (the Zimm–Bragg /
// Poland family reviewed by Wartell & Benight 1985 Phys Rep 126:67), solved
// exactly with a 2-state transfer matrix and forward–backward recursion.
//   - each base pair is closed or open;
//   - two neighbouring closed pairs gain the nearest-neighbour stacking free
//   energy ΔG = ΔH − T·ΔS (SantaLucia 1998 unified parameters), re-anchored
//   to long DNA, because oligonucleotide-derived stacks put polymer Tm
//   several °C too high: each stack class (0, 1 or 2 G·C) gets
//   ΔS' = ΔS + ΔH·κ so that its mean stack melts at the polymer Tm of
//   Frank-Kamenetskii (1971) for the buffer's monovalent ions, plus the
//   Mg2+ as a von Ahsen Na+ equivalent (see polymerKappa);
//   - every internal boundary between a closed and an open region costs
//     σ^½ (an internal loop costs σ). ASSUMED σ = 10⁻⁵; the loop-length
//     (Jacobson–Stockmayer) entropy of Poland–Scheraga models is omitted;
//   - the fully open state is the strand-separated state: bound states carry
//     the association constant K = e^(−ΔG_init/RT)·Z_bound (SantaLucia &
//     Hicks 2004 initiation), and two complementary strands at C each pair
//     by two-strand mass action, K = (1 − u)/(u²·C) (unpairedFraction).
// SYBR fluorescence is taken as proportional to the number of closed base
// pairs; the melt curve is −dF/dT. DMSO shifts the curve by −0.75 °C/%.
// Not modelled: dye binding stabilising the duplex, temperature dependence
// of dye fluorescence, heteroduplexes, the finite heating rate.
// =============================================================================

import {
  KELVIN,
  NN_WC,
  R,
  sodiumEquivalent,
  DMSO_TM_PER_PCT,
  type SaltConditions,
} from "./thermo/nn";

export const MELT_SIGMA = 1e-5; // ASSUMED cooperativity

// Long-DNA anchoring. Frank-Kamenetskii (1971) Biopolymers 10:2623 fitted
// polymer-DNA melting as Tm = 176 − (2.6 − X_GC)·(36 − 7.04·log10[Na+]);
// at 0.195 M it reduces to Marmur & Doty (1962), 69.3 + 0.41·%GC. Each
// stack class (0, 1 or 2 G·C) is mapped so its mean stack melts at that Tm.
// Mg2+ enters as a Na+ equivalent, [Na+]eq = [Mon+] + 120·√[free Mg2+] (mM;
// von Ahsen et al. 2001), so Tm rises monotonically with both Mg2+ and
// monovalent ions. (Earlier versions added the Owczarzy 2008 oligo
// correction without its length term; that removed nearly all of its Mg2+
// dependence and inverted it for GC-rich DNA.)
const CLASS_KEYS = [
  ["AA", "TT", "AT", "TA"],
  ["CA", "TG", "GT", "AC", "CT", "AG", "GA", "TC"],
  ["CG", "GC", "GG", "CC"],
];
const CLASS_MEAN = CLASS_KEYS.map((keys) => [
  keys.reduce((s, k) => s + NN_WC[k]![0], 0) / keys.length,
  keys.reduce((s, k) => s + NN_WC[k]![1], 0) / keys.length,
]);

/** Frank-Kamenetskii 1971 polymer Tm, °C (monovalent ions only, M) */
export function frankKamenetskiiTm(gc: number, naM: number): number {
  return 176 - (2.6 - gc) * (36 - 7.04 * Math.log10(Math.max(naM, 1e-3)));
}

/** Per-class entropy shift κ (1/K) so stack classes reproduce polymer Tm in this buffer */
export function polymerKappa(salt: SaltConditions): number[] {
  const naEq = sodiumEquivalent(salt, "equilibrium");
  return CLASS_MEAN.map(([dH, dS], g) => {
    const target = 1 / (frankKamenetskiiTm(g / 2, naEq) + KELVIN);
    // want (dS + dH·1000·κ)/(dH·1000) = 1/T  ⇒  κ = 1/T − dS/(dH·1000)
    return target - dS! / (dH! * 1000);
  });
}
const isGC = (b: string) => b === "G" || b === "C";
const INIT_DH = 0.2;
const INIT_DS = -5.7;

export interface MeltOptions {
  tMin?: number;
  tMax?: number;
  step?: number;
  sigma?: number;
  /** Concentration of each strand of this product, M (bimolecular term) */
  strandM?: number;
  /** Receives ln K of association (internal; see associationLogK) */
  logKOut?: { value: number };
}

/** Fraction of base pairs closed at temperature tC */
export function fractionPaired(
  seq: string,
  tC: number,
  salt: SaltConditions,
  opts: MeltOptions = {},
): number {
  return meltState(seq, tC, salt, opts).paired;
}

/** Fraction of strands still associated at tC (1 − separated) */
export function fractionBoundAt(
  seq: string,
  tC: number,
  salt: SaltConditions,
  opts: MeltOptions = {},
): number {
  return meltState(seq, tC, salt, opts).bound;
}

/** Temperature at which half the base pairs are open (hyperchromicity midpoint), °C */
export function midpointTm(
  seq: string,
  salt: SaltConditions,
  opts: MeltOptions = {},
): number {
  let lo = 30;
  let hi = 120;
  for (let i = 0; i < 40; i++) {
    const mid = (lo + hi) / 2;
    if (fractionPaired(seq, mid, salt, opts) > 0.5) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}

/** Temperature at which half the strands are separated, °C (bisection) */
export function separationTm(
  seq: string,
  salt: SaltConditions,
  opts: MeltOptions = {},
): number {
  let lo = 30;
  let hi = 120;
  for (let i = 0; i < 40; i++) {
    const mid = (lo + hi) / 2;
    if (fractionBoundAt(seq, mid, salt, opts) > 0.5) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}

export function meltState(
  seq: string,
  tC: number,
  salt: SaltConditions,
  opts: MeltOptions = {},
): { paired: number; bound: number } {
  const L = seq.length;
  if (L < 2) return { paired: 0, bound: 0 };
  const T = tC + KELVIN + DMSO_TM_PER_PCT * (salt.dmsoPct ?? 0);
  const RT = (R / 1000) * T;
  // entropy shift for stacks with 0, 1 or 2 G·C pairs (salt, Mg2+, anchoring)
  const kappa = polymerKappa(salt);
  const wall = Math.sqrt(opts.sigma ?? MELT_SIGMA);
  // stacking weights between i and i+1
  const w = new Float64Array(L - 1);
  for (let i = 0; i < L - 1; i++) {
    const p = NN_WC[seq.slice(i, i + 2)];
    if (!p) {
      w[i] = 1;
      continue;
    }
    const gc = (isGC(seq[i]!) ? 1 : 0) + (isGC(seq[i + 1]!) ? 1 : 0);
    const dS = p[1] + p[0] * 1000 * kappa[gc]!;
    w[i] = Math.exp(-(p[0] - (T * dS) / 1000) / RT);
  }
  // forward pass with per-step scaling
  const fc = new Float64Array(L);
  const fo = new Float64Array(L);
  const scale = new Float64Array(L);
  fc[0] = 1;
  fo[0] = 1;
  scale[0] = 0;
  for (let i = 1; i < L; i++) {
    const c = fc[i - 1]! * w[i - 1]! + fo[i - 1]! * wall;
    const o = fc[i - 1]! * wall + fo[i - 1]!;
    const s = c + o;
    fc[i] = c / s;
    fo[i] = o / s;
    scale[i] = Math.log(s);
  }
  // backward pass
  const bc = new Float64Array(L);
  const bo = new Float64Array(L);
  bc[L - 1] = 1;
  bo[L - 1] = 1;
  const bscale = new Float64Array(L);
  for (let i = L - 2; i >= 0; i--) {
    const c = w[i]! * bc[i + 1]! + wall * bo[i + 1]!;
    const o = wall * bc[i + 1]! + bo[i + 1]!;
    const s = c + o;
    bc[i] = c / s;
    bo[i] = o / s;
    bscale[i] = Math.log(s);
  }
  // log Z over all configurations (including the all-open one)
  let logZall = Math.log(fc[L - 1]! + fo[L - 1]!);
  for (let i = 1; i < L; i++) logZall += scale[i]!;
  // log of the all-open configuration weight is 0; bound part = Zall − 1
  const logZb =
    logZall > 30 ? logZall : Math.log(Math.max(Math.expm1(logZall), 1e-300));
  const C = opts.strandM ?? 1e-8;
  // ln K (M⁻¹) for strand association, all bound states summed
  const logK = -(INIT_DH - (T * INIT_DS) / 1000) / RT + logZb;
  if (opts.logKOut) opts.logKOut.value = logK;
  // fraction of strands paired with a partner (two-strand mass action)
  const pBound = 1 - unpairedFraction(logK + Math.log(C));
  // within bound states, mean closed fraction (all-open excluded; its share
  // of Zall is e^(−logZall), negligible except near full dissociation)
  let prefF = 0;
  const pref = new Float64Array(L);
  for (let i = 0; i < L; i++) {
    prefF += scale[i]!;
    pref[i] = prefF;
  }
  let sufF = 0;
  const suf = new Float64Array(L);
  for (let i = L - 1; i >= 0; i--) {
    sufF += bscale[i]!;
    suf[i] = sufF;
  }
  let closed = 0;
  for (let i = 0; i < L; i++) {
    const logP =
      pref[i]! + Math.log(fc[i]!) + Math.log(bc[i]!) + suf[i]! - logZall;
    closed += Math.exp(logP);
  }
  const meanClosedAll = closed / L;
  const openShare = Math.exp(-logZall);
  const meanClosedBound = openShare < 1 ? meanClosedAll / (1 - openShare) : 0;
  return { paired: pBound * meanClosedBound, bound: pBound };
}

export interface MeltCurve {
  t: number[];
  /** Fraction of base pairs closed */
  paired: number[];
  /** −d(paired)/dT, per °C */
  derivative: number[];
  /** Local maxima of −dF/dT (≥ 10 % of the highest) */
  peaks: { t: number; height: number }[];
}

export function temperatureGrid(opts: MeltOptions = {}): number[] {
  const lo = opts.tMin ?? 60;
  const hi = opts.tMax ?? 98;
  const st = opts.step ?? 0.2;
  const out: number[] = [];
  for (let t = lo; t <= hi + 1e-9; t += st) out.push(+t.toFixed(3));
  return out;
}

export function meltCurve(
  seq: string,
  salt: SaltConditions,
  opts: MeltOptions = {},
): MeltCurve {
  const t = temperatureGrid(opts);
  const paired = t.map((x) => fractionPaired(seq, x, salt, opts));
  const derivative = derivativeOf(t, paired);
  return { t, paired, derivative, peaks: findPeaks(t, derivative) };
}

export function derivativeOf(t: number[], y: number[]): number[] {
  return y.map((_, i) => {
    const a = Math.max(0, i - 1);
    const b = Math.min(y.length - 1, i + 1);
    return b > a ? -(y[b]! - y[a]!) / (t[b]! - t[a]!) : 0;
  });
}

export function findPeaks(
  t: number[],
  d: number[],
  rel = 0.1,
): { t: number; height: number }[] {
  const max = Math.max(0, ...d);
  if (max <= 0) return [];
  const out: { t: number; height: number }[] = [];
  for (let i = 1; i < d.length - 1; i++) {
    if (d[i]! >= d[i - 1]! && d[i]! > d[i + 1]! && d[i]! >= rel * max) {
      // parabolic interpolation of the peak position
      const y0 = d[i - 1]!;
      const y1 = d[i]!;
      const y2 = d[i + 1]!;
      const den = y0 - 2 * y1 + y2;
      const off = den !== 0 ? (0.5 * (y0 - y2)) / den : 0;
      out.push({ t: t[i]! + off * (t[i + 1]! - t[i]!), height: y1 });
    }
  }
  return out;
}

// =============================================================================
// Streaming solver for very long DNA (whole genomes).
//
// Same model as meltState, minus the strand-separation term (irrelevant for
// megabase duplexes), in O(1) memory: the mean paired fraction is the
// derivative of ln Z with respect to a small field h applied to every closed
// base pair, θ = ∂lnZ/∂h / L, taken by a central difference from two forward
// passes. Stacks are pre-encoded once per sequence.
// =============================================================================

const STACK_CODES = (() => {
  const b = "ACGT";
  const keys: string[] = [];
  for (const x of b) for (const y of b) keys.push(x + y);
  return keys;
})();
const NON_ACGT = 255;

/** Encode each dinucleotide step as 0–15 (A,C,G,T order) or 255 */
export function encodeStacks(seq: string): Uint8Array {
  const idx: Record<string, number> = { A: 0, C: 1, G: 2, T: 3 };
  const out = new Uint8Array(Math.max(0, seq.length - 1));
  for (let i = 0; i < seq.length - 1; i++) {
    const a = idx[seq[i]!];
    const b = idx[seq[i + 1]!];
    out[i] = a == null || b == null ? NON_ACGT : a * 4 + b;
  }
  return out;
}

function logZStream(
  stacks: Uint8Array,
  w: Float64Array,
  wall: number,
  field: number,
): number {
  const e = Math.exp(field);
  // first base pair: closed (weight e) or open (1)
  let c = e;
  let o = 1;
  let logScale = 0;
  for (let i = 0; i < stacks.length; i++) {
    const code = stacks[i]!;
    const wi = code === NON_ACGT ? 1 : w[code]!;
    const nc = (c * wi + o * wall) * e;
    const no = c * wall + o;
    const s = nc + no;
    c = nc / s;
    o = no / s;
    logScale += Math.log(s);
  }
  return logScale + Math.log(c + o);
}

/**
 * Fraction of strands left unpaired when two complementary strands, each at
 * concentration C, associate with constant K: x = K·C, and with u the
 * unpaired fraction, K = (1 − u)/(u²·C), so x·u² + u − 1 = 0 and
 * u = 2/(1 + √(1 + 4x)). (Not the excess-partner form 1/(1 + x), which
 * falls off as 1/x instead of 1/√x.) Takes ln x.
 */
export function unpairedFraction(logX: number): number {
  if (logX > 600) return Math.exp(-logX / 2);
  return 2 / (1 + Math.sqrt(1 + 4 * Math.exp(logX)));
}

/** ln K (M⁻¹) of strand association for a duplex at tC (see unpairedFraction) */
export function associationLogK(
  seq: string,
  tC: number,
  salt: SaltConditions,
  opts: MeltOptions = {},
): number {
  const out = { value: -Infinity };
  meltState(seq, tC, salt, { ...opts, logKOut: out });
  return out.value;
}

/** Mean fraction of base pairs closed at tC for a long duplex (streaming) */
export function pairedFractionLong(
  stacks: Uint8Array,
  tC: number,
  salt: SaltConditions,
  opts: { sigma?: number } = {},
): number {
  const L = stacks.length + 1;
  const T = tC + KELVIN + DMSO_TM_PER_PCT * (salt.dmsoPct ?? 0);
  const RT = (R / 1000) * T;
  const kappa = polymerKappa(salt);
  const w = new Float64Array(16);
  STACK_CODES.forEach((k, code) => {
    const p = NN_WC[k]!;
    const gc = (isGC(k[0]!) ? 1 : 0) + (isGC(k[1]!) ? 1 : 0);
    const dS = p[1] + p[0] * 1000 * kappa[gc]!;
    w[code] = Math.exp(-(p[0] - (T * dS) / 1000) / RT);
  });
  const wall = Math.sqrt(opts.sigma ?? MELT_SIGMA);
  const h = 1e-3;
  const theta =
    (logZStream(stacks, w, wall, h) - logZStream(stacks, w, wall, -h)) /
    (2 * h * L);
  return Math.min(1, Math.max(0, theta));
}

/**
 * Absorbance midpoint (half the base pairs open) of a genome made of one or
 * more chromosomes, weighting each by its length. Bisection on temperature.
 */
export function genomeMidpointTm(
  chromosomes: Uint8Array[],
  salt: SaltConditions,
  lo = 40,
  hi = 120,
  tol = 0.005,
): number {
  const total = chromosomes.reduce((s, c) => s + c.length + 1, 0);
  const paired = (t: number) =>
    chromosomes.reduce(
      (s, c) => s + (c.length + 1) * pairedFractionLong(c, t, salt),
      0,
    ) / total;
  while (hi - lo > tol) {
    const mid = (lo + hi) / 2;
    if (paired(mid) > 0.5) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}
