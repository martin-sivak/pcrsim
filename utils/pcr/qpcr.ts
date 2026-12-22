// =============================================================================
// Real-time PCR: detection chemistries, Cq, amplification efficiency,
// standard curves and melt curves of the products.
//
// SYBR Green I: fluorescence ∝ all dsDNA (every product, including primer
//   dimers); see kinetics.ts. Melt curves come from melt.ts.
// Hydrolysis (5'-nuclease) probe: the probe hybridises inside the amplicon
//   and is cleaved by the polymerase's 5'→3' exonuclease as it extends
//   through (Holland et al. 1991 PNAS 88:7276). Per cycle, every extension
//   along a probe-bound strand cleaves one probe with probability
//   θ_probe(T_ext), from the same nearest-neighbour model as the primers
//   (mismatch-aware, so single-mismatch discrimination follows). New
//   extensions on that strand ≈ the increase in duplex copies. Only products
//   containing the probe site give signal. Enzymes without 5'→3' exo give
//   none. Threshold: 1 % of probe cleaved (ASSUMED; instrument-specific).
//   Design guidance: probe Tm ~10 °C above the primers (vendor guidance for
//   5'-nuclease assays), no G at the probe's 5' end (quenches FAM).
// Cq: fixed threshold, interpolated in log space.
// Per-curve efficiency: slope of log10(signal) over the log-linear window
//   (Ramakers et al. 2003 Neurosci Lett 339:62, "LinRegPCR"), here the
//   cycles where the signal is between 1 % and 100 % of the threshold.
// Standard curve: the same reaction at serial dilutions; Cq = m·log10(N0) +
//   b by least squares; E = 10^(−1/m) − 1 (m = −3.32 ⇔ 100 %). Inhibitors
//   carried with the template are diluted with it: if the undiluted sample
//   leaves activity a0 = 1/(1 + I/I50), dilution d leaves 1/(1 + I/(d·I50)).
// =============================================================================

import { siteDuplex } from "./thermo/fold";
import {
  fractionBound,
  primerTm,
  type DuplexParams,
  type SaltConditions,
} from "./thermo/nn";
import { hairpin } from "./thermo/structure";
import {
  simulateAmplification,
  THRESHOLD_NG_UL,
  type KineticsInput,
  type KineticsResult,
  type Polymerase,
} from "./kinetics";
import { meltCurve, temperatureGrid, derivativeOf, findPeaks } from "./melt";
import { AVOGADRO, BP_MASS, gcFraction, reverseComplement } from "./sequence";
import type { Warning } from "./analysis";

export const PROBE_THRESHOLD_FRACTION = 0.01; // ASSUMED

export type Chemistry = "sybr" | "probe";

export interface QpcrOptions {
  chemistry: Chemistry;
  probe?: string;
  /** Probe concentration, µM */
  probeUm?: number;
  dilution?: { factor: number; points: number } | null;
}

// ---- Cq and curve efficiency -----------------------------------------------------

/** Threshold crossing of a per-cycle signal (index = cycle), log interpolation */
export function thresholdCycle(
  signal: number[],
  threshold: number,
): number | null {
  for (let k = 1; k < signal.length; k++) {
    const a = signal[k - 1]!;
    const b = signal[k]!;
    if (b >= threshold && a < threshold) {
      return a > 0 ? k - 1 + Math.log(threshold / a) / Math.log(b / a) : k;
    }
  }
  return null;
}

/** LinRegPCR-style efficiency from the log-linear window below the threshold */
export function curveEfficiency(
  signal: number[],
  threshold: number,
): number | null {
  const pts: [number, number][] = [];
  signal.forEach((s, k) => {
    if (s >= threshold * 0.01 && s <= threshold) pts.push([k, Math.log10(s)]);
  });
  if (pts.length < 3) return null;
  const { slope } = linearFit(pts);
  return 10 ** slope - 1;
}

export function linearFit(pts: [number, number][]) {
  const n = pts.length;
  const mx = pts.reduce((s, p) => s + p[0], 0) / n;
  const my = pts.reduce((s, p) => s + p[1], 0) / n;
  let sxx = 0;
  let sxy = 0;
  let syy = 0;
  for (const [x, y] of pts) {
    sxx += (x - mx) ** 2;
    sxy += (x - mx) * (y - my);
    syy += (y - my) ** 2;
  }
  const slope = sxx > 0 ? sxy / sxx : 0;
  const intercept = my - slope * mx;
  const r2 = sxx > 0 && syy > 0 ? (sxy * sxy) / (sxx * syy) : 1;
  return { slope, intercept, r2 };
}

/** SYBR signal series (ng/µL dsDNA, all products) */
export const sybrSignal = (k: KineticsResult) => k.cycles.map((c) => c.signal);

// ---- Probe ---------------------------------------------------------------------------

export interface ProbeSite {
  productIndex: number;
  /** "+" probe matches the product top strand; "-" the bottom strand */
  strand: "+" | "-";
  /** Start on the product top strand */
  start: number;
  mismatches: number;
  params: DuplexParams;
  overlapsPrimer: boolean;
}

export interface ProbeReport {
  seq: string;
  length: number;
  gc: number;
  tm: number;
  tmAbovePrimers: number;
  sites: ProbeSite[];
  warnings: Warning[];
}

/** Locate the probe (≤ 2 mismatches) on both strands of each product */
export function findProbeSites(
  probe: string,
  products: { sequence?: string; primerLengths?: [number, number] }[],
): ProbeSite[] {
  const out: ProbeSite[] = [];
  const m = probe.length;
  products.forEach((p, pi) => {
    const P = p.sequence;
    if (!P || P.length < m) return;
    const rc = reverseComplement(P);
    let best: ProbeSite | null = null;
    for (const strand of ["+", "-"] as const) {
      const hay = strand === "+" ? P : rc;
      for (let s = 0; s + m <= hay.length; s++) {
        let mm = 0;
        for (let i = 0; i < m && mm <= 2; i++)
          if (hay[s + i] !== probe[i]) mm++;
        if (mm > 2) continue;
        const d = siteDuplex(probe, hay.slice(s, s + m));
        if (!d) continue;
        const start = strand === "+" ? s : P.length - s - m;
        const [mA, mB] = p.primerLengths ?? [0, 0];
        const site: ProbeSite = {
          productIndex: pi,
          strand,
          start,
          mismatches: mm,
          params: {
            dH: d.dH,
            dS: d.dS,
            length: d.pairs,
            gc: d.gc,
            selfComplementary: false,
          },
          overlapsPrimer: start < mA || start + m > P.length - mB,
        };
        if (!best || mm < best.mismatches) best = site;
      }
    }
    if (best) out.push(best);
  });
  return out;
}

export function analyzeProbe(
  probe: string,
  products: {
    sequence?: string;
    kind: string;
    primerLengths?: [number, number];
  }[],
  primerTms: number[],
  salt: SaltConditions,
  pol: Polymerase,
  extendC: number,
  probeUm: number,
): ProbeReport {
  const w: Warning[] = [];
  const pSalt = { ...salt, oligoNm: probeUm * 1000 };
  const tm = primerTm(probe, pSalt);
  const above = tm - Math.max(...primerTms);
  const sites = findProbeSites(probe, products);
  const onTarget = sites.filter(
    (s) => products[s.productIndex]!.kind === "target",
  );
  if (!pol.fiveExo)
    w.push({
      level: "error",
      text: `${pol.label} has no 5'→3' exonuclease activity, so it cannot cleave a hydrolysis probe: no probe signal. Use Taq-based master mixes for 5'-nuclease assays.`,
    });
  if (!onTarget.length)
    w.push({
      level: "error",
      text: "The probe does not bind the target amplicon (≤ 2 mismatches searched on both strands).",
    });
  else if (onTarget.some((s) => s.overlapsPrimer))
    w.push({
      level: "warn",
      text: "The probe overlaps a primer binding site; it should sit between the primers.",
    });
  if (above < 5)
    w.push({
      level: "warn",
      text: `Probe Tm (${tm.toFixed(1)} °C) is only ${above.toFixed(1)} °C above the higher primer Tm; ~10 °C above is usual so the probe is bound before the polymerase arrives.`,
    });
  if (probe[0] === "G")
    w.push({
      level: "info",
      text: "Probe starts with G at its 5' end, which quenches common reporter dyes (FAM).",
    });
  const offSignal = sites.filter(
    (s) => products[s.productIndex]!.kind !== "target",
  );
  if (offSignal.length)
    w.push({
      level: "info",
      text: `The probe also binds ${offSignal.length} non-target product(s); they contribute signal if amplified.`,
    });
  const hp = hairpin(probe, pSalt, extendC);
  if (hp && hp.dG < -1)
    w.push({
      level: "info",
      text: `Probe hairpin at ${extendC} °C (ΔG ${hp.dG.toFixed(1)} kcal/mol) reduces binding.`,
    });
  return {
    seq: probe,
    length: probe.length,
    gc: gcFraction(probe),
    tm,
    tmAbovePrimers: above,
    sites,
    warnings: w,
  };
}

/**
 * Suggest a hydrolysis probe inside an amplicon: a 20–30 nt window on either
 * strand, between the primers, with Tm closest to (highest primer Tm + 9 °C),
 * no G at the 5' end, 30–80 % GC and no run of ≥ 4 G. A model-based starting
 * point, not a validated probe.
 */
export function suggestProbe(
  amplicon: string,
  primerLengths: [number, number],
  primerTms: number[],
  salt: SaltConditions,
  probeUm = 0.25,
): { seq: string; tm: number; strand: "+" | "-" } | null {
  const target = Math.max(...primerTms) + 9;
  const pSalt = { ...salt, oligoNm: probeUm * 1000 };
  const [mA, mB] = primerLengths;
  const from = mA + 2;
  const to = amplicon.length - mB - 2;
  let best: {
    seq: string;
    tm: number;
    strand: "+" | "-";
    score: number;
  } | null = null;
  for (let len = 20; len <= 30; len++) {
    for (let s = from; s + len <= to; s++) {
      const top = amplicon.slice(s, s + len);
      for (const strand of ["+", "-"] as const) {
        const seq = strand === "+" ? top : reverseComplement(top);
        if (seq[0] === "G" || /GGGG/.test(seq) || /[^ACGT]/.test(seq)) continue;
        const gc = gcFraction(seq);
        if (gc < 0.3 || gc > 0.8) continue;
        const tm = primerTm(seq, pSalt);
        const score = Math.abs(tm - target);
        if (!best || score < best.score) best = { seq, tm, strand, score };
      }
    }
  }
  return best && best.score < 4
    ? { seq: best.seq, tm: best.tm, strand: best.strand }
    : null;
}

/** Probe signal per cycle as fraction of probe cleaved (0–1) */
export function probeSignal(
  k: KineticsResult,
  sites: ProbeSite[],
  pol: Polymerase,
  salt: SaltConditions,
  extendC: number,
  probeUm: number,
  volumeUl: number,
): number[] {
  const V = volumeUl * 1e-6;
  const probe0 = probeUm * 1e-6 * V * AVOGADRO;
  let left = probe0;
  const out = [0];
  for (let c = 1; c < k.cycles.length; c++) {
    let cleaved = 0;
    if (pol.fiveExo) {
      const cs = { ...salt, mgFreeMm: k.cycles[c]!.mgFreeMm };
      for (const s of sites) {
        const dN =
          k.cycles[c]!.copies[s.productIndex]! -
          k.cycles[c - 1]!.copies[s.productIndex]!;
        if (dN <= 0) continue;
        const theta = fractionBound(
          s.params,
          extendC,
          cs,
          Math.max(left / (V * AVOGADRO), 1e-15),
        );
        cleaved += dN * theta;
      }
    }
    cleaved = Math.min(cleaved, left);
    left -= cleaved;
    out.push(1 - left / probe0);
  }
  return out;
}

// ---- Standard curve -------------------------------------------------------------

export interface StandardPoint {
  copies: number;
  dilution: number;
  cq: number | null;
  inhibitorActivity: number;
}

export interface StandardCurve {
  points: StandardPoint[];
  /** Detected points left out of the linear range at each end */
  excludedTop: number;
  excludedBottom: number;
  /** Why the top was trimmed: carried-over inhibitor (when set) or other non-linearity */
  topCause: "inhibitor" | "nonlinear" | null;
  /** Most concentrated wells that never crossed the threshold (counted in excludedTop) */
  undetectedTop: number;
  /**
   * Detected wells with fewer than MIN_FIT_COPIES expected copies (counted in
   * excludedBottom): most replicates of such wells would be negative or
   * Poisson-scattered, so they are not quantifiable
   */
  belowLod: number;
  slope: number | null;
  intercept: number | null;
  r2: number | null;
  efficiency: number | null;
  /** Points used in the fit */
  used: number;
}

export function standardCurve(
  base: KineticsInput,
  cqOf: (k: KineticsResult) => number | null,
  factor: number,
  points: number,
): StandardCurve {
  const a0 = base.reaction.inhibitorActivity ?? 1;
  const out: StandardPoint[] = [];
  for (let i = 0; i < points; i++) {
    const d = factor ** i;
    const act = a0 >= 1 ? 1 : 1 / (1 + (1 / a0 - 1) / d);
    const input: KineticsInput = {
      ...base,
      templateCopies: base.templateCopies / d,
      amplicons: base.amplicons.map((a) => ({
        ...a,
        templateCopies:
          a.templateCopies != null ? a.templateCopies / d : undefined,
      })),
      reaction: { ...base.reaction, inhibitorActivity: act },
    };
    out.push({
      copies: base.templateCopies / d,
      dilution: d,
      cq: cqOf(simulateAmplification(input)),
      inhibitorActivity: act,
    });
  }
  // Leading wells with no Cq (e.g. fully inhibited) are excluded at the top;
  // wells below ~3 copies are not quantifiable (P(0 copies) = e^−λ ≥ 5 %)
  let undetectedTop = 0;
  while (undetectedTop < out.length && out[undetectedTop]!.cq == null)
    undetectedTop++;
  const detected = out
    .slice(undetectedTop)
    .filter((p) => p.cq != null && p.copies > 0);
  const quant = detected.filter((p) => p.copies >= MIN_FIT_COPIES);
  const belowLod = detected.length - quant.length;
  const pts = quant.map(
    (p) => [Math.log10(p.copies), p.cq!] as [number, number],
  );
  const empty = (used: number): StandardCurve => ({
    points: out,
    excludedTop: undetectedTop,
    excludedBottom: belowLod,
    topCause: undetectedTop ? (a0 < 1 ? "inhibitor" : "nonlinear") : null,
    undetectedTop,
    belowLod,
    slope: null,
    intercept: null,
    r2: null,
    efficiency: null,
    used,
  });
  if (pts.length < 2) return empty(pts.length);
  // Linear dynamic range, keeping at least three points. Equal dilution
  // steps should give equal Cq steps: drop an end point whose step to its
  // neighbour is off the median step by more than STEP_TOLERANCE cycles
  // (inhibition or saturation at the top, dimer competition at the bottom),
  // then, while the fit is still poor (R² < 0.98), the end point further
  // from the line.
  let lo = 0;
  let hi = pts.length;
  while (hi - lo > 3) {
    const w = pts.slice(lo, hi);
    const steps = w.slice(1).map((p, i) => p[1] - w[i]![1]);
    const med = [...steps].sort((x, y) => x - y)[Math.floor(steps.length / 2)]!;
    const offTop = Math.abs(steps[0]! - med);
    const offBottom = Math.abs(steps.at(-1)! - med);
    if (Math.max(offTop, offBottom) > STEP_TOLERANCE) {
      if (offTop >= offBottom) lo++;
      else hi--;
      continue;
    }
    const f = linearFit(w);
    if (f.r2 >= 0.98) break;
    const resid = (p: [number, number]) =>
      Math.abs(p[1] - (f.slope * p[0] + f.intercept));
    if (resid(w[0]!) >= resid(w.at(-1)!)) lo++;
    else hi--;
  }
  const fit = pts.slice(lo, hi);
  const f = linearFit(fit);
  const excludedTop = undetectedTop + lo;
  // a slope shallower than −1 cycle/decade means E > 900 %: no efficiency
  const efficiency = f.slope < -1 ? 10 ** (-1 / f.slope) - 1 : null;
  return {
    points: out,
    excludedTop,
    excludedBottom: pts.length - hi + belowLod,
    topCause: excludedTop ? (a0 < 1 ? "inhibitor" : "nonlinear") : null,
    undetectedTop,
    belowLod,
    slope: f.slope,
    intercept: f.intercept,
    r2: f.r2,
    efficiency,
    used: fit.length,
  };
}

/**
 * Notes on a standard curve: what was left out of the fit and why, and
 * signs that the fitted range is still distorted. A well within 3 cycles of
 * the no-template control is attributed to primer dimers.
 */
export function standardCurveWarnings(
  sc: StandardCurve,
  ntcCq: number | null,
): Warning[] {
  const out: Warning[] = [];
  if (sc.points.length && sc.points.every((p) => p.cq == null)) {
    out.push({
      level: "error",
      text: "Standard curve: no dilution reached the threshold, not even the most concentrated; the amplification warnings above give the cause.",
    });
    return out;
  }
  // detected wells in fit order (undetected tops and sub-copy wells aside)
  const pts = sc.points
    .slice(sc.undetectedTop)
    .filter((p) => p.cq != null && p.copies >= 3);
  const topFitted = sc.excludedTop - sc.undetectedTop;
  const lowFitted = sc.excludedBottom - sc.belowLod;
  const fitted = pts.slice(topFitted, topFitted + sc.used);
  const excludedTop = pts.slice(0, topFitted);
  const excludedLow = pts.slice(
    topFitted + sc.used,
    topFitted + sc.used + lowFitted,
  );
  // a well whose Cq comes within 3 cycles of the no-template control is
  // set by primer dimers, not by its template
  const nearNtc = (p: { cq: number | null }) =>
    ntcCq != null && p.cq != null && ntcCq - p.cq < 3;
  const describe = (list: typeof pts, other: string) => {
    const d = list.filter(nearNtc).length;
    return d === list.length
      ? "Cq within 3 cycles of the no-template control: primer dimers set it"
      : d
        ? `${d} within 3 cycles of the no-template control (primer dimers), the rest ${other}`
        : other;
  };
  const parts: string[] = [];
  if (sc.undetectedTop)
    parts.push(
      `the ${sc.undetectedTop} most concentrated well(s) never crossed the threshold${sc.topCause === "inhibitor" ? " (carried-over inhibitor, diluted out further down)" : ""}`,
    );
  if (excludedTop.length)
    parts.push(
      `the ${excludedTop.length} most concentrated point(s) step off the dilution pattern (${describe(excludedTop, sc.topCause === "inhibitor" ? "carried-over inhibitor, diluted out further down" : "saturation at high input")})`,
    );
  if (excludedLow.length)
    parts.push(
      `the ${excludedLow.length} most dilute point(s) step off the pattern (${describe(excludedLow, "late Cq near the threshold")})`,
    );
  if (sc.belowLod)
    parts.push(
      `${sc.belowLod} well(s) with under 3 expected copies are not quantifiable (most replicates would be negative or scattered)`,
    );
  if (parts.length)
    out.push({
      level: "warn",
      text: `Standard curve: ${parts.join("; ")}.${sc.efficiency != null ? ` Efficiency is fitted on the remaining ${sc.used}.` : ""}`,
    });
  if (sc.slope != null && sc.efficiency == null)
    out.push({
      level: "error",
      text: `Standard curve: Cq barely changes with dilution (slope ${sc.slope.toFixed(2)}), so no efficiency can be derived${fitted.some(nearNtc) ? "; primer dimers set the Cq in these wells" : ""}.`,
    });
  const inhibited = fitted.filter((p) => p.inhibitorActivity < 0.95).length;
  if (sc.efficiency != null && (inhibited || sc.efficiency > 1.05))
    out.push({
      level: "warn",
      text: `Standard curve: efficiency ${(sc.efficiency * 100).toFixed(0)} %${inhibited ? `; ${inhibited} fitted well(s) still carry enough inhibitor to delay them, which flattens the curve` : ""}${sc.efficiency > 1.05 ? ". Above ~105 % usually means inhibition or pipetting error at the concentrated end, not real super-doubling" : ""}. Dilute further before fitting.`,
    });

  return out;
}

/** Fewest expected copies per well for a standard-curve point to be fitted */
export const MIN_FIT_COPIES = 3;
/** Largest deviation of an end Cq step from the median step, cycles */
export const STEP_TOLERANCE = 0.5;

// ---- Melt curves of the final reaction --------------------------------------------

export interface ProductMelt {
  productIndex: number;
  kind: string;
  length: number;
  peaks: { t: number; height: number }[];
}

export interface ReactionMelt {
  t: number[];
  /** −dF/dT of the whole reaction (arbitrary units, max = 1) */
  total: number[];
  /** −dF/dT of each melted product, scaled consistently with total */
  perProduct: {
    productIndex: number;
    kind: string;
    length: number;
    values: number[];
  }[];
  products: ProductMelt[];
  peaks: { t: number; height: number }[];
}

const MAX_MELT_PRODUCTS = 6;
const MAX_MELT_BP = 3000;

export function reactionMelt(
  products: {
    sequence?: string;
    kind: string;
    length: number;
    copies: number;
  }[],
  salt: SaltConditions,
  volumeUl: number,
): ReactionMelt | null {
  const t = temperatureGrid({ tMin: 60, tMax: 98, step: 0.25 });
  const totalBp = products.reduce((s, p) => s + p.copies * p.length, 0);
  if (!(totalBp > 0)) return null;
  const chosen = products
    .map((p, i) => ({ p, i, bp: p.copies * p.length }))
    .filter(
      (x) =>
        x.p.sequence && x.p.length <= MAX_MELT_BP && x.bp >= 0.005 * totalBp,
    )
    .sort((a, b) => b.bp - a.bp)
    .slice(0, MAX_MELT_PRODUCTS);
  if (!chosen.length) return null;
  const V = volumeUl * 1e-6;
  const fluor = new Array<number>(t.length).fill(0);
  const per: ReactionMelt["perProduct"] = [];
  const meltProducts: ProductMelt[] = [];
  for (const { p, i, bp } of chosen) {
    const curve = meltCurve(p.sequence!, salt, {
      tMin: 60,
      tMax: 98,
      step: 0.25,
      strandM: Math.max(p.copies / (V * AVOGADRO), 1e-12),
    });
    // weight by base pairs present
    const values = curve.paired.map((f) => f * bp);
    values.forEach((v, j) => (fluor[j] += v));
    per.push({
      productIndex: i,
      kind: p.kind,
      length: p.length,
      values: derivativeOf(t, values),
    });
    meltProducts.push({
      productIndex: i,
      kind: p.kind,
      length: p.length,
      peaks: curve.peaks,
    });
  }
  const total = derivativeOf(t, fluor);
  const max = Math.max(...total, 1e-300);
  return {
    t,
    total: total.map((v) => v / max),
    perProduct: per.map((x) => ({
      ...x,
      values: x.values.map((v) => v / max),
    })),
    products: meltProducts,
    peaks: findPeaks(t, total),
  };
}

export const SYBR_THRESHOLD = THRESHOLD_NG_UL;
export const massPerCopyNg = (lengthBp: number) =>
  (lengthBp * BP_MASS * 1e9) / AVOGADRO;
