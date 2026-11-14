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
//   Owczarzy 2008 Mg2+ increment (see polymerKappa);
//   - every internal boundary between a closed and an open region costs
//     σ^½ (an internal loop costs σ). ASSUMED σ = 10⁻⁵; the loop-length
//     (Jacobson–Stockmayer) entropy of Poland–Scheraga models is omitted;
//   - the fully open state is the strand-separated state: bound states carry
//     the bimolecular factor e^(−ΔG_init/RT)·C (SantaLucia & Hicks 2004
//     initiation, C = product strand concentration).
// SYBR fluorescence is taken as proportional to the number of closed base
// pairs; the melt curve is −dF/dT. DMSO shifts the curve by −0.75 °C/%.
// Not modelled: dye binding stabilising the duplex, temperature dependence
// of dye fluorescence, heteroduplexes, the finite heating rate.
// =============================================================================

import {
  KELVIN,
  NN_WC,
  R,
  owczarzyDelta,
  DMSO_TM_PER_PCT,
  type SaltConditions,
} from "./thermo/nn";

export const MELT_SIGMA = 1e-5; // ASSUMED cooperativity

// Long-DNA anchoring. Frank-Kamenetskii (1971) Biopolymers 10:2623 fitted
// polymer-DNA melting as Tm = 176 − (2.6 − X_GC)·(36 − 7.04·log10[Na+]);
// at 0.195 M it reduces to Marmur & Doty (1962), 69.3 + 0.41·%GC. Each
// stack class (0, 1 or 2 G·C) is mapped so its mean stack melts at that Tm
// for the buffer's monovalent ions; Mg2+ is added as the Owczarzy 2008
// increment over monovalent-only conditions (an extrapolation to long DNA).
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
  const mon = salt.monovalentMm / 1000;
  const monoOnly: SaltConditions = { ...salt, mgMm: 0, dntpMm: 0, mgFreeMm: 0 };
  const hasMg = (salt.mgFreeMm ?? salt.mgMm) > 0;
  return CLASS_MEAN.map(([dH, dS], g) => {
    const f = g / 2;
    const target = 1 / (frankKamenetskiiTm(f, mon) + KELVIN);
    const mg = hasMg ? owczarzyDelta(f, salt) - owczarzyDelta(f, monoOnly) : 0;
    // want (dS + dH·1000·κ)/(dH·1000) = 1/T  ⇒  κ = 1/T − dS/(dH·1000)
    return target + mg - dS! / (dH! * 1000);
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
  /** Strand concentration of this product, M (for the bimolecular term) */
  strandM?: number;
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
  const logB = -(INIT_DH - (T * INIT_DS) / 1000) / RT + Math.log(C);
  const logBound = logB + logZb;
  // fraction of molecules in a bound state
  const pBound = 1 / (1 + Math.exp(-logBound));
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
