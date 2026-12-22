// npm run mismatch-fit: fits MISMATCH_PENALTY (binding.ts) to the digitized
// single-mismatch medians of Lefever et al. 2013 Fig. 2B, with leave-one-
// position-out validation, and writes data/mismatch-fit.json.
import { writeFileSync } from "node:fs";
import fig from "../../tests/fixtures/lefever-fig2b.json";
import { MISMATCH_PENALTY } from "../../utils/pcr/binding";
import { lefeverSummary, runLefever } from "./lefever";
import { nelderMead } from "../../tests/pcr/qpcrBench";

const mixes = Object.values(fig.medians) as number[][];
const median = (xs: number[]) => {
  const s = [...xs].sort((a, b) => a - b);
  return (s[(s.length - 1) >> 1]! + s[s.length >> 1]!) / 2;
};
export const TARGET = fig.distances.map((_, d) => median(mixes.map((m) => m[d]!)));

const cache = new Map<string, number[]>();
function modelAt(a: number, lambda: number): number[] {
  const key = `${a.toFixed(4)}|${lambda.toFixed(4)}`;
  if (!cache.has(key)) {
    const saved = { ...MISMATCH_PENALTY };
    Object.assign(MISMATCH_PENALTY, { a, lambda });
    try {
      cache.set(key, lefeverSummary(runLefever()).single.slice(0, 5).map((r) => r.median));
    } finally {
      Object.assign(MISMATCH_PENALTY, saved);
    }
  }
  return cache.get(key)!;
}

function fit(use: number[]) {
  const loss = ([a, l]: number[]) => {
    if (!(a! > 0 && a! < 15 && l! > 0.2 && l! < 20)) return 1e9;
    const m = modelAt(a!, l!);
    return use.reduce((s, d) => s + (m[d]! - TARGET[d]!) ** 2, 0);
  };
  const x = nelderMead(loss, [4.5, 2], [1, 1], 60);
  return { a: x[0]!, lambda: x[1]!, sse: loss(x) };
}

const all = fit([0, 1, 2, 3, 4]);
const lopo = [0, 1, 2, 3, 4].map((d) => {
  const f = fit([0, 1, 2, 3, 4].filter((x) => x !== d));
  const pred = modelAt(f.a, f.lambda)[d]!;
  return { heldOut: d, a: f.a, lambda: f.lambda, predicted: pred, target: TARGET[d]!, error: pred - TARGET[d]! };
});
const fitted = modelAt(all.a, all.lambda);
const out = {
  target: TARGET,
  mixRange: fig.distances.map((_, d) => [Math.min(...mixes.map((m) => m[d]!)), Math.max(...mixes.map((m) => m[d]!))]),
  fit: { a: all.a, lambda: all.lambda, model: fitted },
  lopo,
  lopoMae: lopo.reduce((s, r) => s + Math.abs(r.error), 0) / lopo.length,
};
writeFileSync("data/mismatch-fit.json", JSON.stringify(out, null, 1) + "\n");
console.log(JSON.stringify(out, null, 1));
