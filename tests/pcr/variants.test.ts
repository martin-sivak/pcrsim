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

const actb = EXAMPLES[0]!;
const gapdh = EXAMPLES[1]!;
const body = (t: string) => t.split("\n").slice(1).join("");
const mix = (a = 0.5) =>
  `>ACTB fraction=${a}\n${body(actb.template)}\n>GAPDH fraction=${1 - a}\n${body(gapdh.template)}`;
const duplex = (over: Partial<SimulationInput> = {}) =>
  simulate({
    ...base,
    template: mix(),
    extraPairs: [
      { name: "GAPDH", forward: gapdh.forward, reverse: gapdh.reverse },
    ],
    ...over,
  });

describe("multiplex", () => {
  it("amplifies one target per primer pair", () => {
    const r = duplex();
    const targets = r.products.filter((p) => p.kind === "target");
    expect(targets.map((t) => t.length).sort()).toEqual([197, 250]);
    expect(new Set(targets.map((t) => t.pair))).toEqual(new Set([0, 1]));
    expect(r.primers).toHaveLength(4);
    expect(r.primerNames).toEqual(["F", "R", "F2", "R2"]);
  });

  it("checks dimers across every primer combination", () => {
    const r = duplex({
      extraPairs: [
        {
          name: "Bad",
          forward: "ACGTACGTAAACCCGGGTTT",
          reverse: "TTTAAACCCGGGTTTACGTA",
        },
      ],
      templateAmount: 0,
    });
    expect(
      r.products.some((p) => p.kind === "primer-dimer" && p.id.includes("F2")),
    ).toBe(true);
  });

  it("a dominant target starves the other late in the run", () => {
    const share = (a: number) => {
      const r = duplex({ template: mix(a), templateAmount: 1e6 });
      const g = r.products.find(
        (p) => p.kind === "target" && p.pair === 1,
      )!.massNg;
      return g;
    };
    // GAPDH input drops 10× (from 50 % to 5 % of the mix), but its yield drops less,
    // and ACTB grows: shared polymerase/dNTP competition
    expect(share(0.95)).toBeLessThan(share(0.5));
  });

  it("primer limitation of the dominant pair rebalances yields", () => {
    // 99 % ACTB template; GAPDH:ACTB yield ratio with equal primers vs ACTB primers at 0.03 µM
    const ratio = (actbUm?: number) => {
      const r = simulate({
        ...base,
        template: mix(0.99),
        templateAmount: 1e6,
        protocol: { ...DEFAULT_PROTOCOL, cycles: 40 },
        forward: gapdh.forward,
        reverse: gapdh.reverse,
        extraPairs: [
          {
            name: "ACTB",
            forward: actb.forward,
            reverse: actb.reverse,
            primerUm: actbUm,
          },
        ],
      });
      const m = (k: number) =>
        r.products.find((p) => p.kind === "target" && p.pair === k)!.massNg;
      return m(0) / m(1);
    };
    expect(ratio(0.03)).toBeGreaterThan(2 * ratio());
  });
});

describe("RT-PCR", () => {
  const rt = (
    priming: "gene-specific" | "oligo-dT" | "random",
    eff = 0.5,
    over: Partial<SimulationInput> = {},
  ) => simulate({ ...base, rt: { priming, efficiency: eff }, ...over });
  const target = (r: ReturnType<typeof simulate>) =>
    r.products.find((p) => p.kind === "target")!;

  it("delays Ct relative to DNA by about log2(1/coverage) plus a lag for single-stranded cDNA", () => {
    const dna = simulate(base).kinetics!.ct!;
    const r = rt("gene-specific", 0.5);
    const cov = r.rtCoverage![0]!.coverage;
    expect(cov).toBeLessThan(0.5);
    expect(cov).toBeGreaterThan(0.4);
    const ct = r.kinetics!.ct!;
    expect(ct - dna).toBeGreaterThan(Math.log2(1 / cov));
    expect(ct - dna).toBeLessThan(Math.log2(1 / cov) + 2.5);
  });

  it("oligo(dT) coverage falls with distance from the 3' end; random priming with amplicon length", () => {
    const r = rt("oligo-dT");
    const cov = r.rtCoverage![0]!.coverage;
    // ACTB amplicon starts at 477 of 1812 nt: ~1335 nt from the 3' end
    expect(cov).toBeCloseTo(0.5 * Math.exp(-(1812 - 476) / 2000), 2);
    expect(rt("random").rtCoverage![0]!.coverage).toBeCloseTo(
      0.5 * Math.exp(-250 / 800),
      3,
    );
  });

  it("RT efficiency scales the effective input", () => {
    expect(rt("gene-specific", 0.1).kinetics!.ct!).toBeGreaterThan(
      rt("gene-specific", 0.9).kinetics!.ct! + 2.5,
    );
    expect(target(rt("gene-specific", 0)).massNg).toBe(0);
  });
});
