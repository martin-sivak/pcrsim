import { describe, expect, it } from "vitest";
import { BENCHMARKS } from "../../utils/pcr/benchmarks";
import { computeBenchmarks } from "./benchStats";

// The site shows BENCHMARKS; this test recomputes every number from the
// fixtures so published accuracy claims can never drift from the model.
describe("published benchmark numbers", () => {
  const live = computeBenchmarks() as unknown as Record<
    string,
    Record<string, number>
  >;
  for (const row of BENCHMARKS) {
    it(`${row.label} vs ${row.reference}`, () => {
      const s = live[row.id]!;
      expect(s.n).toBe(row.n);
      for (const k of ["mae", "median", "p90", "max", "bias"] as const) {
        expect(Math.abs(s[k]! - row[k]), `${row.id}.${k}`).toBeLessThan(0.006);
      }
    });
  }
});
