// Shared benchmark computations: used by the tests that guard the published
// numbers in utils/pcr/benchmarks.ts.
import structRef from "../fixtures/structure-reference.json";
import tmRef from "../fixtures/tm-reference.json";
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
