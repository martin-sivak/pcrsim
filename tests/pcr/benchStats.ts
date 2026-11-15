// Shared benchmark computations: used by the tests that guard the published
// numbers in utils/pcr/benchmarks.ts.
import structRef from "../fixtures/structure-reference.json";
import tmRef from "../fixtures/tm-reference.json";
import { mulberry32 } from "../../utils/pcr/math";
import { foldDimer, foldHairpin } from "../../utils/pcr/thermo/fold";
import {
  nnParams,
  tmFromParams,
  type SaltConditions,
} from "../../utils/pcr/thermo/nn";

export const P3: SaltConditions = {
  monovalentMm: 50,
  mgMm: 1.5,
  dntpMm: 0.6,
  oligoNm: 50,
  method: "santalucia1998",
};

export interface ErrorStats {
  n: number;
  mae: number;
  median: number;
  p90: number;
  max: number;
  bias: number;
}

export function stats(
  pairs: [number | null | undefined, number | null | undefined][],
): ErrorStats {
  const d = pairs
    .filter(
      (p): p is [number, number] =>
        p[0] != null && p[1] != null && Number.isFinite(p[1]),
    )
    .map(([ref, me]) => me - ref);
  const abs = d.map(Math.abs).sort((a, b) => a - b);
  const q = (f: number) =>
    abs[Math.min(abs.length - 1, Math.floor(f * abs.length))]!;
  return {
    n: d.length,
    mae: abs.reduce((a, b) => a + b, 0) / abs.length,
    median: q(0.5),
    p90: q(0.9),
    max: abs.at(-1)!,
    bias: d.reduce((a, b) => a + b, 0) / d.length,
  };
}

export function computeBenchmarks() {
  const tmP3 = stats(
    tmRef.rows.map((r) => [
      r.primer3,
      tmFromParams(nnParams(r.seq), { ...r, method: "santalucia1998" }),
    ]),
  );
  const tmOw = stats(
    tmRef.rows.map((r) => [
      r.owczarzy2008,
      tmFromParams(nnParams(r.seq), { ...r, method: "owczarzy2008" }),
    ]),
  );
  return {
    tmPrimer3: tmP3,
    tmOwczarzy: tmOw,
    hairpinDG: stats(
      structRef.hairpin.map((r) => [r.dG, foldHairpin(r.seq, P3)?.dG]),
    ),
    homodimerDG: stats(
      structRef.homodimer.map((r) => [r.dG, foldDimer(r.seq, r.seq, P3)?.dG]),
    ),
    heterodimerDG: stats(
      structRef.heterodimer.map((r) => [r.dG, foldDimer(r.a, r.b, P3)?.dG]),
    ),
    mismatchedDG: stats(
      structRef.mismatched.map((r) => [r.dG, foldDimer(r.a, r.b, P3)?.dG]),
    ),
    mismatchedTm: stats(
      structRef.mismatched.map((r) => [r.tm, foldDimer(r.a, r.b, P3)?.tm]),
    ),
  };
}

/** Dimer agreement when ends are scored with Primer3's rule instead (diagnostic) */
export function computeEndRuleCheck() {
  const p3 = (a: string, b: string) =>
    foldDimer(a, b, P3, 37, false, "primer3")?.dG;
  return {
    homodimerDG: stats(
      structRef.homodimer.map((r) => [r.dG, p3(r.seq, r.seq)]),
    ),
    heterodimerDG: stats(
      structRef.heterodimer.map((r) => [r.dG, p3(r.a, r.b)]),
    ),
  };
}

/**
 * Measured-Tm errors with sequences, not measurements, as the unit: the 443
 * measurements cover 127 duplexes, several at 5+ salt levels, so they are
 * not independent. Cluster bootstrap over sequences (2000 resamples, fixed
 * seed) gives 95 % intervals for each method's MAE and their difference.
 */
export function measuredTmBootstrap(
  rows: { seq: string; tm: number }[],
  predict: Record<string, (i: number) => number>,
  resamples = 2000,
  seed = 443,
) {
  const bySeq = new Map<string, number[]>();
  rows.forEach((r, i) => bySeq.set(r.seq, [...(bySeq.get(r.seq) ?? []), i]));
  const clusters = [...bySeq.values()];
  const methods = Object.keys(predict);
  // per cluster: sum of |error| per method, and count
  const sums = clusters.map((idx) =>
    methods.map((m) =>
      idx.reduce((s, i) => s + Math.abs(predict[m]!(i) - rows[i]!.tm), 0),
    ),
  );
  const rnd = mulberry32(seed);
  const draws: number[][] = methods.map(() => []);
  const diffs: number[] = [];
  for (let b = 0; b < resamples; b++) {
    const tot = methods.map(() => 0);
    let n = 0;
    for (let k = 0; k < clusters.length; k++) {
      const c = Math.floor(rnd() * clusters.length);
      n += clusters[c]!.length;
      methods.forEach((_, m) => (tot[m]! += sums[c]![m]!));
    }
    const mae = tot.map((t) => t / n);
    mae.forEach((v, m) => draws[m]!.push(v));
    diffs.push(mae[0]! - mae[1]!);
  }
  const ci = (xs: number[]) => {
    const s = [...xs].sort((a, b) => a - b);
    return [s[Math.floor(0.025 * s.length)]!, s[Math.floor(0.975 * s.length)]!];
  };
  // per-sequence MAE (each duplex weighted once)
  const perSeq = methods.map(
    (_, m) =>
      clusters.reduce((s, idx, c) => s + sums[c]![m]! / idx.length, 0) /
      clusters.length,
  );
  return {
    sequences: clusters.length,
    methods: Object.fromEntries(
      methods.map((m, k) => [
        m,
        { perSequenceMae: perSeq[k]!, ci: ci(draws[k]!) as [number, number] },
      ]),
    ),
    difference: ci(diffs) as [number, number],
  };
}
