import { describe, expect, it } from "vitest";
import { EXAMPLES } from "../../utils/pcr/examples";
import {
  DEFAULT_PROTOCOL,
  simulate,
  type SimulationInput,
} from "../../utils/pcr/simulate";
import { monteCarlo } from "../../utils/pcr/stochastic";

const ex = EXAMPLES[0]!;
const base: SimulationInput = {
  template: ex.template,
  forward: ex.forward,
  reverse: ex.reverse,
  circular: false,
  templateAmount: 10,
  templateUnit: "copies",
  protocol: { ...DEFAULT_PROTOCOL, cycles: 40 },
  volumeUl: 50,
  primerUm: 0.5,
  dntpUm: 200,
  mgMm: 1.5,
  monovalentMm: 50,
  polymeraseId: "taq",
  units: 1.25,
  fast: true,
};
function mc(copies: number, seed = 7) {
  const r = simulate({ ...base, templateAmount: copies });
  const k = r.products.findIndex((p) => p.kind === "target");
  return {
    det: r.kinetics!.ct!,
    mc: monteCarlo(
      r.kinetics!,
      k,
      r.products[k]!.length,
      50,
      copies,
      2000,
      seed,
    ),
  };
}

describe("Monte Carlo replicates", () => {
  it("drop out with probability e^(−λ)", () => {
    for (const lambda of [0.5, 2, 5]) {
      const { mc: m } = mc(lambda);
      expect(m.dropout).toBeCloseTo(Math.exp(-lambda), 1);
      // single molecules cross the threshold near cycle 40, so some
      // positive replicates are still undetected after 40 cycles
      expect(m.detected).toBeLessThanOrEqual(1 - m.dropout + 1e-9);
    }
  });

  it("detects every positive replicate given enough cycles", () => {
    const r = simulate({
      ...base,
      templateAmount: 2,
      protocol: { ...base.protocol, cycles: 50 },
    });
    const k = r.products.findIndex((p) => p.kind === "target");
    const m = monteCarlo(r.kinetics!, k, r.products[k]!.length, 50, 2, 2000, 3);
    expect(m.detected).toBeCloseTo(1 - m.dropout, 6);
    expect(m.dropout).toBeCloseTo(Math.exp(-2), 1);
  });

  it("Ct spread shrinks as template input grows", () => {
    const sd = [3, 30, 3000].map((n) => mc(n).mc.sdCt!);
    expect(sd[0]).toBeGreaterThan(sd[1]!);
    expect(sd[1]).toBeGreaterThan(sd[2]!);
    expect(sd[2]).toBeLessThan(0.15);
  });

  it("mean Ct stays close to the deterministic Ct at high input", () => {
    const { det, mc: m } = mc(1e4);
    expect(Math.abs(m.meanCt! - det)).toBeLessThan(0.1);
  });

  it("is reproducible for a given seed", () => {
    expect(mc(5, 42).mc.cts).toEqual(mc(5, 42).mc.cts);
  });
});
