import { describe, expect, it } from "vitest";
import { EXAMPLES } from "../../utils/pcr/examples";
import { annealAt } from "../../utils/pcr/kinetics";
import { reverseComplement } from "../../utils/pcr/sequence";
import {
  DEFAULT_PROTOCOL,
  simulate,
  type SimulationInput,
} from "../../utils/pcr/simulate";

const ex = EXAMPLES[0]!;
export const base: SimulationInput = {
  template: ex.template,
  forward: ex.forward,
  reverse: ex.reverse,
  circular: false,
  templateAmount: 1e4,
  templateUnit: "copies",
  protocol: DEFAULT_PROTOCOL,
  volumeUl: 50,
  primerUm: 0.5,
  dntpUm: 200,
  mgMm: 1.5,
  monovalentMm: 50,
  polymeraseId: "taq",
  units: 1.25,
  fast: true,
};
export function filler(n: number, seed: number) {
  let x = seed;
  let s = "";
  for (let i = 0; i < n; i++) {
    x = (x * 1103515245 + 12345) % 2 ** 31;
    s += "ACGT"[(x >> 16) & 3];
  }
  return s;
}

describe("touchdown", () => {
  it("steps the annealing temperature down to the final value", () => {
    const p = {
      ...DEFAULT_PROTOCOL,
      annealC: 58,
      touchdown: { startC: 66, stepC: 1, everyCycles: 2 },
    };
    expect([1, 2, 3, 4, 15, 16, 17, 30].map((c) => annealAt(p, c))).toEqual([
      66, 66, 65, 65, 59, 59, 58, 58,
    ]);
    expect(annealAt({ ...p, touchdown: null }, 5)).toBe(58);
  });

  it("raises the target:off-target ratio compared with a constant low annealing temperature", () => {
    // exact target + a reverse-primer site with mismatches 3 and 7 nt from the 3' end
    const flip = (c: string) => (c === "A" ? "C" : "A");
    const R = ex.reverse;
    const n = R.length;
    const mm = [...R]
      .map((c, i) => (i === n - 4 || i === n - 8 ? flip(c) : c))
      .join("");
    const t =
      filler(100, 1) +
      ex.forward +
      filler(200, 2) +
      reverseComplement(R) +
      filler(300, 3) +
      reverseComplement(mm) +
      filler(100, 4);
    const ratio = (td: boolean) => {
      const r = simulate({
        ...base,
        template: t,
        protocol: {
          ...DEFAULT_PROTOCOL,
          annealC: 52,
          touchdown: td ? { startC: 64, stepC: 1, everyCycles: 1 } : null,
        },
      });
      const target = r.products.find((p) => p.kind === "target")!.massNg;
      const off = r.products.find(
        (p) => p.kind === "off-target" && p.length === 563,
      )!.massNg;
      return target / off;
    };
    expect(ratio(true)).toBeGreaterThan(3 * ratio(false));
  });
});
