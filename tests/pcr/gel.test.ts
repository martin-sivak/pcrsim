import { describe, expect, it } from "vitest";
import {
  agaroseMigration,
  dnaStainIntensity,
  resolvingRange,
} from "../../utils/gel/agarose";
import { layoutGel } from "../../utils/gel/render";

describe("agarose migration", () => {
  it("smaller fragments travel further", () => {
    const m = agaroseMigration(1.5);
    expect(m(100)).toBeGreaterThan(m(500));
    expect(m(500)).toBeGreaterThan(m(3000));
  });

  it("is close to linear in log(bp) inside the resolving range", () => {
    const m = agaroseMigration(1.2);
    const [lo, hi] = resolvingRange(1.2);
    const mid = Math.sqrt(lo * hi);
    const linearMid = (m(lo) + m(hi)) / 2;
    expect(Math.abs(m(mid) - linearMid)).toBeLessThan(0.01);
  });

  it("higher % gels resolve smaller fragments", () => {
    expect(resolvingRange(2)[0]).toBeLessThan(resolvingRange(0.7)[0]);
    // a 300 bp band is better separated from 400 bp on 2 % than on 0.7 %
    const d = (p: number) =>
      agaroseMigration(p)(300) - agaroseMigration(p)(400);
    expect(d(2)).toBeGreaterThan(d(0.7));
  });

  it("does not crush small fragments together on a 1 % gel", () => {
    const m = agaroseMigration(1);
    expect(m(100) - m(200)).toBeGreaterThan(0.035);
    expect(m(200) - m(500)).toBeGreaterThan(0.08);
  });

  it("interpolates between tabulated percentages", () => {
    const [lo, hi] = resolvingRange(1.0);
    expect(lo).toBeGreaterThan(400);
    expect(lo).toBeLessThan(500);
    expect(hi).toBeGreaterThan(6000);
    expect(hi).toBeLessThan(7000);
  });
});

describe("staining and layout", () => {
  it("brightness rises with mass and saturates", () => {
    expect(dnaStainIntensity(0)).toBe(0);
    expect(dnaStainIntensity(10)).toBeLessThan(dnaStainIntensity(50));
    expect(dnaStainIntensity(1000)).toBeGreaterThan(0.99);
  });

  it("places bands by migration and drops ones that run off", () => {
    const lay = layoutGel(
      [
        {
          label: "L",
          bands: [
            { size: 1, amount: 1 },
            { size: 2, amount: 1 },
          ],
        },
      ],
      {
        width: 300,
        height: 300,
        migration: (s) => (s === 1 ? 0.5 : 1.2),
        intensity: () => 1,
      },
    );
    expect(lay.bandY[0]![0]).toBeCloseTo(lay.top + 0.5 * lay.runLength, 6);
    expect(lay.bandY[0]![1]).toBeNull();
  });
});
