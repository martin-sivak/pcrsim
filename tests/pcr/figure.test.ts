// data/pcr-figure.json is simulator output reused elsewhere (martin-sivak.com
// home page); this test fails the build if it stops matching the engine. Regenerate the figure with `npm run figures` after changing the model.
import { describe, expect, it } from "vitest";
import committed from "../../data/pcr-figure.json";
import { dilutionFigure } from "../../scripts/figures/pcrDilution";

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
