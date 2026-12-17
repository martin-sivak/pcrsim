// The home-page figure is committed data; it must still be what the engine
// produces. Regenerate with `npm run figures` after changing the model.
import { describe, expect, it } from "vitest";
import committed from "../../data/pcr-figure.json";
import { dilutionFigure } from "../../scripts/figures/pcrDilution";

describe("home-page dilution figure", () => {
  it("matches the engine's current output", () => {
    const fresh = dilutionFigure();
    expect(committed.threshold).toBeCloseTo(fresh.threshold, 6);
    expect(committed.series.length).toBe(fresh.series.length);
    committed.series.forEach((s, i) => {
      const f = fresh.series[i]!;
      expect(s.copies).toBe(f.copies);
      expect(Math.abs(s.cq - f.cq)).toBeLessThan(0.01);
      s.signal.forEach((v, c) =>
        expect(Math.abs(v - f.signal[c]!)).toBeLessThan(1e-3),
      );
    });
  });
});
