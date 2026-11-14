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

describe("published validation numbers", async () => {
  const { DILUTION_BENCHMARK, LOW_COPY_BENCHMARK, MELT_BENCHMARK } =
    await import("../../utils/pcr/benchmarks");
  const { dilutionBenchmark, lowCopyBenchmark } = await import("./qpcrBench");
  const { midpointTm } = await import("../../utils/pcr/melt");
  const { gcFraction } = await import("../../utils/pcr/sequence");

  it("low-copy noise vs Ruijter et al. 2013", () => {
    const live = lowCopyBenchmark();
    LOW_COPY_BENCHMARK.forEach((row, i) => {
      expect(live[i]!.copies).toBe(row.copies);
      expect(live[i]!.replicates).toBe(row.replicates);
      expect(Math.abs(live[i]!.observedSd - row.observedSd)).toBeLessThan(
        0.002,
      );
      expect(Math.abs(live[i]!.predictedSd - row.predictedSd)).toBeLessThan(
        0.002,
      );
    });
  });

  for (const row of DILUTION_BENCHMARK)
    it(`dilution prediction: ${row.dataset}`, () => {
      const live = dilutionBenchmark(row.dataset as never);
      expect(live.dilutions).toBe(row.dilutions);
      expect(Math.abs(live.modelMae - row.modelMae)).toBeLessThan(0.002);
      expect(Math.abs(live.idealMae - row.idealMae)).toBeLessThan(0.002);
      expect(Math.abs(live.shapeRmsePct - row.shapeRmsePct)).toBeLessThan(0.06);
    }, 60000);

  it("long-DNA melting vs Marmur & Doty", () => {
    const rnd = (n: number, seed: number, gc: number) => {
      let x = seed;
      let s = "";
      for (let i = 0; i < n; i++) {
        x = (x * 1103515245 + 12345) % 2 ** 31;
        const u = ((x >> 8) & 0xffff) / 65536;
        x = (x * 1103515245 + 12345) % 2 ** 31;
        const b = (x >> 16) & 1;
        s += u < gc ? (b ? "G" : "C") : b ? "A" : "T";
      }
      return s;
    };
    const ssc = { monovalentMm: 195, mgMm: 0, dntpMm: 0, oligoNm: 300 };
    const d = [0.3, 0.4, 0.5, 0.6, 0.7].map((gc) => {
      const s = rnd(2000, 21, gc);
      return Math.abs(midpointTm(s, ssc) - (69.3 + 0.41 * gcFraction(s) * 100));
    });
    expect(d.length).toBe(MELT_BENCHMARK.n);
    expect(
      Math.abs(d.reduce((a, b) => a + b, 0) / d.length - MELT_BENCHMARK.mae),
    ).toBeLessThan(0.006);
    expect(Math.abs(Math.max(...d) - MELT_BENCHMARK.max)).toBeLessThan(0.006);
  });
});
