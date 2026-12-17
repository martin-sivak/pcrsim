// The home page shows simulator output and quotes simulator numbers. Both are
// committed text, so these tests fail the build if either stops matching the
// engine. Regenerate the figure with `npm run figures` after changing the model.
import { describe, expect, it } from "vitest";
import committed from "../../data/pcr-figure.json";
import { site } from "../../data/site";
import { dilutionFigure } from "../../scripts/figures/pcrDilution";
import {
  DILUTION_BENCHMARK,
  LOW_COPY_BENCHMARK,
  MEASURED_TM_BENCHMARK,
} from "../../utils/pcr/benchmarks";

describe("home-page dilution figure", () => {
  it("matches the engine's current output", () => {
    const fresh = dilutionFigure();
    expect(committed.example).toBe(fresh.example);
    expect(committed.cycles).toBe(fresh.cycles);
    expect(committed.threshold).toBeCloseTo(fresh.threshold, 6);
    expect(committed.series.length).toBe(fresh.series.length);
    committed.series.forEach((s, i) => {
      const f = fresh.series[i]!;
      expect(s.copies).toBe(f.copies);
      expect(Math.abs(s.cq - f.cq)).toBeLessThan(0.01);
      expect(s.signal.length).toBe(f.signal.length);
      s.signal.forEach((v, c) =>
        expect(Math.abs(v - f.signal[c]!)).toBeLessThan(1e-3),
      );
    });
  });
});

describe("home-page simulator claims", () => {
  const facts = site.simulator.facts.map((f) => f.text).join(" ");

  it("quotes the measured-Tm benchmark as computed", () => {
    const m = MEASURED_TM_BENCHMARK;
    expect(facts).toContain(`${m.n} measured melting temperatures`);
    expect(facts).toContain(`of ${m.sequences} DNA duplexes`);
    expect(facts).toContain(`${m.split.independent.n} held out`);
  });

  it("names each published qPCR dataset it is benchmarked on", () => {
    expect(DILUTION_BENCHMARK.length).toBe(4);
    for (const name of ["Guescini", "Rutledge", "Boggy", "Lievens"])
      expect(facts).toContain(name);
    // low-copy replicate noise (LOW_COPY_BENCHMARK)
    expect(LOW_COPY_BENCHMARK.length).toBeGreaterThan(0);
    expect(facts).toContain("Ruijter 2013");
  });

  it("states the dilution verdict the simulator page derives", () => {
    const mean = (k: "modelMae" | "e100Mae" | "e90Mae") =>
      DILUTION_BENCHMARK.reduce((a, d) => a + d[k], 0) /
      DILUTION_BENCHMARK.length;
    // "no better than perfect doubling, and worse than assuming 90 %"
    expect(mean("modelMae")).toBeGreaterThanOrEqual(mean("e100Mae") - 0.05);
    expect(mean("modelMae")).toBeGreaterThan(mean("e90Mae"));
  });
});
