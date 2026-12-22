// Benchmarks of the amplification model against published real-time PCR
// data (tests/fixtures/qpcr-datasets.json, extracted from the qpcR package by
// scripts/bench/gen_qpcr_fixtures.py). Used by benchmarks.test.ts to guard the
// numbers published in utils/pcr/benchmarks.ts.
//
// Primer and template sequences of these assays are not part of the data, so
// the benchmarks test sequence-independent behaviour:
//   1. Low-copy noise: Cq spread and non-detects across 94 replicates at
//      known copy numbers vs the Monte Carlo model (no fitting).
//   2. Dilution prediction: fit three assay parameters (input copies,
//      polymerase capacity, intrinsic efficiency) plus a fluorescence scale
//      to the most concentrated dilution only, then predict the Cq of every
//      other dilution from the dilution factor. Compared with naive
//      extrapolations from the same top curve (its own efficiency, E = 1,
//      E = 0.9) and with a leave-one-out standard curve as a reference.
import data from "../fixtures/qpcr-datasets.json";
import { EXAMPLES } from "../../utils/pcr/examples";
import {
  simulateAmplification,
  type KineticsInput,
} from "../../utils/pcr/kinetics";
import { thresholdCycle } from "../../utils/pcr/qpcr";
import { DEFAULT_PROTOCOL, simulate } from "../../utils/pcr/simulate";
import { monteCarlo } from "../../utils/pcr/stochastic";
import { phi as normalCdf } from "../../utils/pcr/math";

type Dataset = (typeof data.datasets)[keyof typeof data.datasets];

// ---- Observed curves ------------------------------------------------------------

/**
 * Baseline: median of cycles 2–6, subtracted (early enough for curves that
 * rise from cycle ~9, robust to single noisy readings)
 */
export function baselineCorrect(curve: number[]): number[] {
  const base = curve.slice(1, 6).sort((a, b) => a - b);
  const b = base[Math.floor(base.length / 2)]!;
  return curve.map((v) => v - b);
}

/** Dilution groups ordered from most to least concentrated */
export function orderedGroups(ds: Dataset) {
  const groups = Object.entries(ds.groups as Record<string, number[][]>).map(
    ([key, curves]) => ({
      key,
      curves: curves.map(baselineCorrect),
    }),
  );
  // order by the mean cycle at which curves reach half their maximum
  const half = (c: number[]) => c.findIndex((v) => v >= 0.5 * Math.max(...c));
  const mean = (g: { curves: number[][] }) =>
    g.curves.reduce((s, c) => s + half(c), 0) / g.curves.length;
  return groups.sort((a, b) => mean(a) - mean(b));
}

/** Common threshold: 10 % of the median plateau of the most concentrated group */
export function datasetThreshold(
  groups: ReturnType<typeof orderedGroups>,
): number {
  const tops = groups[0]!.curves
    .map((c) => Math.max(...c))
    .sort((a, b) => a - b);
  return 0.1 * tops[Math.floor(tops.length / 2)]!;
}

const meanCurve = (curves: number[][]) =>
  curves[0]!.map(
    (_, k) => curves.reduce((s, c) => s + c[k]!, 0) / curves.length,
  );

const mean = (xs: number[]) => xs.reduce((s, v) => s + v, 0) / xs.length;
const sd = (xs: number[]) => {
  const m = mean(xs);
  return Math.sqrt(xs.reduce((s, v) => s + (v - m) ** 2, 0) / (xs.length - 1));
};

// ---- Model scaffold ----------------------------------------------------------------

/** Kinetic input of a generic single-product SYBR assay (the ACTB example) */
function scaffold(cycles: number): KineticsInput {
  const ex = EXAMPLES[0]!;
  const r = simulate({
    template: ex.template,
    forward: ex.forward,
    reverse: ex.reverse,
    circular: false,
    templateAmount: 1e4,
    templateUnit: "copies",
    protocol: { ...DEFAULT_PROTOCOL, annealC: 60, extendC: 72, cycles },
    volumeUl: 20,
    primerUm: 0.3,
    dntpUm: 200,
    mgMm: 1.5,
    monovalentMm: 50,
    polymeraseId: "taq",
    units: 0.5,
    fast: true,
  });
  const k = r.kineticsInput!;
  const t = k.amplicons.findIndex((a) => a.kind === "target");
  return { ...k, amplicons: [k.amplicons[t]!] };
}

function modelCurve(
  base: KineticsInput,
  n0: number,
  capacity: number,
  eff: number,
): number[] {
  const k = simulateAmplification({
    ...base,
    templateCopies: n0,
    amplicons: base.amplicons.map((a) => ({ ...a, templateCopies: n0 })),
    reaction: {
      ...base.reaction,
      units: base.reaction.units * capacity,
      efficiencyScale: eff,
    },
  });
  // observed data start at cycle 1; the model also records cycle 0
  return k.cycles.slice(1).map((c) => c.signal);
}

/**
 * Efficiency from the log-linear phase (3–30 % of the plateau), the window
 * where baseline noise no longer dominates (cf. LinRegPCR, Ramakers 2003)
 */
export function windowEfficiency(curve: number[]): number | null {
  const plateau = Math.max(...curve);
  const pts: [number, number][] = [];
  curve.forEach((v, k) => {
    if (v >= 0.03 * plateau && v <= 0.3 * plateau) pts.push([k, Math.log10(v)]);
  });
  if (pts.length < 3) return null;
  const mx = pts.reduce((s, p) => s + p[0], 0) / pts.length;
  const my = pts.reduce((s, p) => s + p[1], 0) / pts.length;
  const slope =
    pts.reduce((s, [x, y]) => s + (x - mx) * (y - my), 0) /
    pts.reduce((s, [x]) => s + (x - mx) ** 2, 0);
  return 10 ** slope - 1;
}

/** Nelder–Mead minimiser (small, deterministic) */
export function nelderMead(
  f: (x: number[]) => number,
  x0: number[],
  step: number[],
  iters = 400,
): number[] {
  const n = x0.length;
  let simplex = [
    x0,
    ...x0.map((_, i) => x0.map((v, j) => (i === j ? v + step[i]! : v))),
  ];
  let vals = simplex.map(f);
  for (let it = 0; it < iters; it++) {
    const order = vals
      .map((v, i) => [v, i] as const)
      .sort((a, b) => a[0] - b[0]);
    simplex = order.map(([, i]) => simplex[i]!);
    vals = order.map(([v]) => v);
    const centroid = x0.map(
      (_, j) => simplex.slice(0, n).reduce((s, p) => s + p[j]!, 0) / n,
    );
    const worst = simplex[n]!;
    const at = (t: number) => centroid.map((c, j) => c + t * (worst[j]! - c));
    const xr = at(-1);
    const fr = f(xr);
    if (fr < vals[0]!) {
      const xe = at(-2);
      const fe = f(xe);
      [simplex[n], vals[n]] = fe < fr ? [xe, fe] : [xr, fr];
    } else if (fr < vals[n - 1]!) {
      [simplex[n], vals[n]] = [xr, fr];
    } else {
      const xc = at(0.5);
      const fc = f(xc);
      if (fc < vals[n]!) [simplex[n], vals[n]] = [xc, fc];
      else {
        simplex = simplex.map((p, i) =>
          i === 0
            ? p
            : p.map((v, j) => simplex[0]![j]! + 0.5 * (v - simplex[0]![j]!)),
        );
        vals = simplex.map(f);
      }
    }
  }
  let best = 0;
  vals.forEach((v, i) => {
    if (v < vals[best]! || !Number.isFinite(vals[best]!)) best = i;
  });
  return simplex[best]!;
}

// ---- Benchmark 1: low-copy noise -------------------------------------------------

export interface LowCopyRow {
  copies: number;
  replicates: number;
  observedSd: number;
  /** 95 % CI of the observed SD (χ², n − 1 df; assumes normal Cq) */
  observedSdLo: number;
  observedSdHi: number;
  predictedSd: number;
  /** Poisson sampling alone: SD of log2(k), k ~ Poisson(copies), k ≥ 1 */
  poissonSd: number;
  /**
   * Model plus a constant technical SD added in quadrature. The technical SD
   * is taken from the 15 000-copy level, where sampling noise is negligible,
   * so this column has one fitted number.
   */
  withTechnicalSd: number;
  observedDetected: number;
  predictedDetected: number;
  observedMeanCq: number;
}

export function lowCopyBenchmark(seed = 2013): LowCopyRow[] {
  const ds = data.datasets.dil4reps94;
  const groups = orderedGroups(ds);
  const thr = datasetThreshold(groups);
  const nCycles = ds.cycles.length;
  const base = scaffold(nCycles);
  // The qpcR column labels (F15_…, F15000_…) run opposite to the data: the
  // "F15" curves come up first and have the smallest spread. Copy numbers are
  // therefore assigned by Cq order (most concentrated = 15 000), which the
  // ~3.3-cycle steps and the Poisson-sized spread at the last level confirm.
  const labels = groups.map((g) => Number(g.key)).sort((a, b) => b - a);
  const rows: LowCopyRow[] = groups
    .map((g, i) => {
      const copies = labels[i]!;
      const cqs = g.curves.map((c) => thresholdCycle(c, thr));
      const detected = cqs.filter((c): c is number => c != null);
      // model: same nominal copies, Poisson + branching (stochastic.ts)
      const k = simulateAmplification({
        ...base,
        templateCopies: copies,
        amplicons: base.amplicons.map((a) => ({
          ...a,
          templateCopies: copies,
        })),
      });
      const mc = monteCarlo(
        k,
        0,
        base.amplicons[0]!.length,
        base.reaction.volumeUl,
        copies,
        4000,
        seed,
      );
      const n = detected.length;
      const ci = (q: number) =>
        sd(detected) * Math.sqrt((n - 1) / chiSquareQuantile(q, n - 1));
      return {
        copies,
        replicates: g.curves.length,
        observedSd: sd(detected),
        observedSdLo: ci(0.975),
        observedSdHi: ci(0.025),
        predictedSd: mc.sdCt ?? 0,
        poissonSd: poissonLog2Sd(copies),
        withTechnicalSd: 0,
        observedDetected: detected.length / g.curves.length,
        predictedDetected: mc.detected,
        observedMeanCq: mean(detected),
      };
    })
    .sort((a, b) => a.copies - b.copies);
  const top = rows.at(-1)!;
  const tech2 = Math.max(0, top.observedSd ** 2 - top.predictedSd ** 2);
  rows.forEach(
    (r) => (r.withTechnicalSd = Math.sqrt(r.predictedSd ** 2 + tech2)),
  );
  return rows;
}

/** SD of log2(k) for k ~ Poisson(λ) conditioned on k ≥ 1 */
export function poissonLog2Sd(lambda: number): number {
  let w = 0;
  let m1 = 0;
  let m2 = 0;
  let logP = -lambda; // log P(k = 0)
  const hi = Math.ceil(lambda + 12 * Math.sqrt(lambda) + 20);
  for (let k = 1; k <= hi; k++) {
    logP += Math.log(lambda) - Math.log(k);
    const p = Math.exp(logP);
    const x = Math.log2(k);
    w += p;
    m1 += p * x;
    m2 += p * x * x;
  }
  const mu = m1 / w;
  return Math.sqrt(Math.max(0, m2 / w - mu * mu));
}

/** χ² quantile, Wilson–Hilferty (good to <1 % for df ≥ 30) */
function chiSquareQuantile(q: number, df: number): number {
  // inverse normal by bisection on phi
  let lo = -8;
  let hi = 8;
  for (let i = 0; i < 60; i++) {
    const mid = (lo + hi) / 2;
    if (normalCdf(mid) < q) lo = mid;
    else hi = mid;
  }
  const z = (lo + hi) / 2;
  const c = 2 / (9 * df);
  return df * (1 - c + z * Math.sqrt(c)) ** 3;
}

// ---- Benchmark 2: dilution prediction ---------------------------------------------

export interface DilutionRow {
  dataset: string;
  dilutions: number;
  /** Mean absolute error of predicted Cq for dilutions 2…n, cycles */
  modelMae: number;
  /** Dilutions the model predicted never to cross the threshold (excluded from modelMae) */
  modelMissed: number;
  /** Baselines from the top curve only: its own log-linear efficiency, E = 1, E = 0.9 */
  idealMae: number;
  e100Mae: number;
  e90Mae: number;
  /**
   * Leave-one-out standard curve: each dilution predicted from a straight-line
   * fit to all the others. Uses far more information than the model (every
   * other dilution, not just the top one), so it is a reference, not a peer (a fixed
   * E = 0.9 matches it on these assays, which run near 90 %).
   */
  looMae: number;
  /** RMS deviation of predicted curves from observed, % of plateau */
  shapeRmsePct: number;
  /**
   * MAK2 (Boggy & Woolf 2010), the published single-curve mechanistic
   * model, fitted to the same top curve and run at D0/d^i: the
   * same-information peer of the model.
   */
  mak2Mae: number;
  /** Dilutions MAK2 never brought over the threshold */
  mak2Missed: number;
}

export function dilutionBenchmark(
  name: keyof typeof data.datasets,
  competitionScale?: number,
): DilutionRow {
  const ds = data.datasets[name];
  const groups = orderedGroups(ds);
  const thr = datasetThreshold(groups);
  const obs = groups.map((g) => meanCurve(g.curves));
  const obsCq = groups.map((g) =>
    mean(
      g.curves
        .map((c) => thresholdCycle(c, thr))
        .filter((c): c is number => c != null),
    ),
  );
  const plateau = Math.max(...obs[0]!);
  const base0 = scaffold(ds.cycles.length);
  const base: KineticsInput =
    competitionScale == null
      ? base0
      : {
          ...base0,
          reaction: { ...base0.reaction, competitionScale },
        };
  const top = obs[0]!;
  const topPlateau = Math.max(...top);

  // fit log10 N0, log10 capacity, efficiency scale on the top dilution; the
  // fluorescence scale is solved by linear least squares for each candidate
  const scaleFor = (m: number[]) => {
    const num = m.reduce((s, v, i) => s + v * top[i]!, 0);
    const den = m.reduce((s, v) => s + v * v, 0);
    return den > 0 ? num / den : 0;
  };
  const loss = (x: number[]) => {
    const [lg, lc, e] = x as [number, number, number];
    if (e < 0.5 || e > 1.03 || lc < -3 || lc > 3 || lg < -1 || lg > 12)
      return 1e30;
    const m = modelCurve(base, 10 ** lg, 10 ** lc, e);
    const s = scaleFor(m);
    // linear residuals (plateau) + log residuals over the exponential phase
    // (3–30 % of plateau), each normalised, so both parts of the curve count
    let lin = 0;
    let logr = 0;
    m.forEach((v, i) => {
      lin += ((s * v - top[i]!) / topPlateau) ** 2;
      const o = top[i]!;
      if (o >= 0.03 * topPlateau && o <= 0.3 * topPlateau && s * v > 0)
        logr += (Math.log10(s * v) - Math.log10(o)) ** 2;
    });
    const l = lin + logr;
    return Number.isFinite(l) ? l : 1e30;
  };
  // multi-start: the surface has shallow local minima along the
  // capacity–efficiency ridge
  let best = nelderMead(loss, [4, 0, 1], [1, 0.5, 0.05], 300);
  for (const x0 of [
    [6, 1, 0.9],
    [8, 2, 0.95],
    [3, -1, 0.85],
    [7, 0.5, 1],
  ]) {
    const x = nelderMead(loss, x0, [1, 0.5, 0.05], 300);
    if (loss(x) < loss(best)) best = x;
  }
  best = nelderMead(loss, best, [0.2, 0.1, 0.01], 200);
  const [lg, lc, e] = best as [number, number, number];
  const s = scaleFor(modelCurve(base, 10 ** lg, 10 ** lc, e));

  const d = ds.dilution;
  const eTop = windowEfficiency(top) ?? 1;
  const errModel: number[] = [];
  const errIdeal: number[] = [];
  const errE100: number[] = [];
  const errE90: number[] = [];
  const errLoo: number[] = [];
  const errMak2: number[] = [];
  let mak2Missed = 0;
  const mak = fitMak2(top, d);
  let missed = 0;
  let sq = 0;
  let n = 0;
  groups.forEach((_, i) => {
    const pred = modelCurve(base, 10 ** lg / d ** i, 10 ** lc, e).map(
      (v) => v * s,
    );
    pred.forEach((v, k) => {
      sq += ((v - obs[i]![k]!) / plateau) ** 2;
      n++;
    });
    if (i === 0) return;
    const cqModel = thresholdCycle(pred, thr);
    if (cqModel != null) errModel.push(Math.abs(cqModel - obsCq[i]!));
    else missed++;
    const fromTop = (eff: number) =>
      Math.abs(obsCq[0]! + (i * Math.log(d)) / Math.log(1 + eff) - obsCq[i]!);
    errIdeal.push(fromTop(eTop));
    errE100.push(fromTop(1));
    errE90.push(fromTop(0.9));
    // least-squares line Cq = a + b·j through every other dilution j
    const js = obsCq.map((_, j) => j).filter((j) => j !== i);
    const mj = mean(js);
    const mc = mean(js.map((j) => obsCq[j]!));
    const b =
      js.reduce((t, j) => t + (j - mj) * (obsCq[j]! - mc), 0) /
      js.reduce((t, j) => t + (j - mj) ** 2, 0);
    errLoo.push(Math.abs(mc + b * (i - mj) - obsCq[i]!));
    const cqMak = thresholdCycle(
      mak2Curve(mak.d0 / d ** i, mak.k, top.length),
      thr,
    );
    if (cqMak != null) errMak2.push(Math.abs(cqMak - obsCq[i]!));
    else mak2Missed++;
  });
  return {
    dataset: name,
    dilutions: groups.length,
    modelMae: mean(errModel),
    modelMissed: missed,
    idealMae: mean(errIdeal),
    e100Mae: mean(errE100),
    e90Mae: mean(errE90),
    looMae: mean(errLoo),
    shapeRmsePct: 100 * Math.sqrt(sq / n),
    mak2Mae: errMak2.length ? mean(errMak2) : NaN,
    mak2Missed,
  };
}

// ---- MAK2 (Boggy & Woolf 2010 PLoS ONE 5:e12355) ---------------------------------
// F_n = F_{n-1} + k·ln(1 + F_{n-1}/k), F_0 = D0, in fluorescence units of the
// baseline-corrected curve. Fitted, as in the original, to the cycles up to
// the maximum of the first derivative (the end of the exponential phase),
// with a constant background term; D0 and k on log scales.

export function mak2Curve(d0: number, k: number, n: number, bg = 0): number[] {
  const out: number[] = [];
  let f = d0;
  for (let c = 1; c <= n; c++) {
    f = f + k * Math.log(1 + f / k);
    out.push(f + bg);
  }
  return out;
}

export function fitMak2(curve: number[], _d = 10): { d0: number; k: number } {
  // last cycle used: maximum of the first difference
  let kmax = 1;
  for (let c = 1; c < curve.length; c++)
    if (curve[c]! - curve[c - 1]! > curve[kmax]! - curve[kmax - 1]!) kmax = c;
  const use = curve.slice(0, kmax + 1);
  const plateau = Math.max(...curve);
  const loss = (x: number[]) => {
    const [ld0, lk, bg] = x as [number, number, number];
    const m = mak2Curve(10 ** ld0, 10 ** lk, use.length, bg * plateau);
    let l = 0;
    m.forEach((v, i) => (l += ((v - use[i]!) / plateau) ** 2));
    return Number.isFinite(l) ? l : 1e30;
  };
  const lk0 = Math.log10(0.1 * plateau);
  let best = [Math.log10(plateau) - 10, lk0, 0];
  let bestL = loss(best);
  // multi-start over D0: the likelihood surface is ridged
  for (let s = -14; s <= -2; s += 2) {
    const x = nelderMead(loss, [Math.log10(plateau) + s, lk0, 0], [1, 0.5, 0.01], 600);
    const l = loss(x);
    if (l < bestL) [best, bestL] = [x, l];
  }
  return { d0: 10 ** best[0]!, k: 10 ** best[1]! };
}

// batsch4/5 are excluded: their groups do not sort in label order and the
// Cq steps (~1 cycle per annotated 4-fold dilution) imply efficiencies > 200 %,
// so the annotation does not describe the curves.
export const DILUTION_DATASETS = [
  "guescini1",
  "rutledge",
  "boggy",
  "lievens1",
] as const;
