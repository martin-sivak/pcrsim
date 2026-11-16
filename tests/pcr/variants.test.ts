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
    // GAPDH's yield when its template is 50 % vs 5 % of the mix: ACTB takes
    // the shared polymerase and dNTPs
    const gapdhYield = (actbShare: number) =>
      duplex({ template: mix(actbShare), templateAmount: 1e6 }).products.find(
        (p) => p.kind === "target" && p.pair === 1,
      )!.massNg;
    expect(gapdhYield(0.95)).toBeLessThan(gapdhYield(0.5));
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

describe("nested PCR", () => {
  // outer pair = GAPDH-like design on the ACTB cDNA: use ACTB positions around the target
  const seq = body(actb.template);
  const outerF = seq.slice(380, 401);
  const outerR = reverseComplement(seq.slice(820, 841));

  it("round 2 amplifies the inner target from round-1 product", async () => {
    const { runAll } = await import("../../utils/pcr/run");
    const r = runAll({
      input: { ...base, templateAmount: 20 },
      replicates: 0,
      nested: {
        outerForward: outerF,
        outerReverse: outerR,
        round1Cycles: 20,
        transferUl: 1,
      },
    });
    expect(r.round1!.products.find((p) => p.kind === "target")!.length).toBe(
      841 - 380,
    );
    const inner = r.main.products.find(
      (p) => p.kind === "target" && p.length === 250,
    )!;
    expect(inner).toBeDefined();
    expect(r.transferFraction).toBeCloseTo(1 / 50, 9);
    // nested from 20 copies beats a single 30-cycle round from 20 copies
    const single = simulate({ ...base, templateAmount: 20 }).products.find(
      (p) => p.kind === "target",
    )!;
    expect(inner.massNg).toBeGreaterThan(single.massNg);
  });

  it("reports round-1 errors instead of running round 2", async () => {
    const { runAll } = await import("../../utils/pcr/run");
    const r = runAll({
      input: base,
      replicates: 0,
      nested: {
        outerForward: "ACGT",
        outerReverse: outerR,
        round1Cycles: 20,
        transferUl: 1,
      },
    });
    expect(r.main.errors.length).toBeGreaterThan(0);
  });
});

describe("annealing gradient", () => {
  it("returns one lane per temperature with falling yield above Tm", async () => {
    const { runAll } = await import("../../utils/pcr/run");
    const r = runAll({
      input: base,
      replicates: 0,
      gradient: { fromC: 52, toC: 70, lanes: 7 },
    });
    const g = r.gradient!;
    expect(g.map((x) => x.annealC)).toEqual([52, 55, 58, 61, 64, 67, 70]);
    expect(g.at(-1)!.targetNg).toBeLessThan(g[0]!.targetNg / 10);
    expect(g[0]!.massNg).toHaveLength(r.main.products.length);
  });
});

describe("5'-tailed primers", () => {
  it("amplify the target with the tails added, and say so", () => {
    const r = simulate({
      ...base,
      forward: "CCGGAATTC" + ex.forward,
      reverse: "TAATACGACTCACTATAGGG" + ex.reverse,
    });
    const t = r.products.find((p) => p.kind === "target")!;
    expect(t).toBeDefined();
    expect(t.length).toBe(ex.expectedProductBp + 9 + 20);
    expect(t.massNg).toBeGreaterThan(
      0.3 * simulate(base).products.find((p) => p.kind === "target")!.massNg,
    );
    expect(r.warnings.some((w) => /5' tail/.test(w.text))).toBe(true);
  });
});

describe("intended pair on a variant template", () => {
  it("reports a mismatched target, not an off-target product and no target", () => {
    const t = body(ex.template);
    const i = t.indexOf(reverseComplement(ex.reverse));
    // one substitution in the reverse site, 6 nt from the primer's 3' end
    const j = i + 6;
    const variant = t.slice(0, j) + (t[j] === "A" ? "C" : "A") + t.slice(j + 1);
    const r = simulate({ ...base, template: variant });
    const target = r.products.find((p) => p.kind === "target")!;
    expect(target).toBeDefined();
    expect(target.length).toBe(ex.expectedProductBp);
    expect(target.product!.mismatched).toBe(true);
    expect(target.product!.rev.mismatchFrom3).toEqual([6]);
    expect(r.warnings.some((w) => /No intended product/.test(w.text))).toBe(
      false,
    );
    expect(r.warnings.some((w) => /mismatched sites/.test(w.text))).toBe(true);
    // one internal mismatch costs little yield once products carry the primer
    expect(target.massNg).toBeGreaterThan(
      0.5 * simulate(base).products.find((p) => p.kind === "target")!.massNg,
    );
  });
});

describe("warnings that reflect the inputs", () => {
  it("RT from total RNA uses the transcript abundance", () => {
    const rna = (copiesPerNg?: number) =>
      simulate({
        ...base,
        templateAmount: 10,
        templateUnit: "ng",
        rt: { priming: "gene-specific", efficiency: 0.5, copiesPerNg },
      });
    expect(rna(1e4).templateCopies).toBeCloseTo(1e5, 0);
    expect(
      rna().warnings.some((w) => /pure target transcript/.test(w.text)),
    ).toBe(true);
    expect(
      rna(1e4).warnings.some((w) => /pure target transcript/.test(w.text)),
    ).toBe(false);
  });

  it("a multiplex yield gap that the template ratio explains is not an imbalance", () => {
    const r = duplex({ template: mix(0.99), templateAmount: 1e4 });
    expect(r.warnings.some((w) => /Multiplex imbalance/.test(w.text))).toBe(
      false,
    );
  });
});

describe("polymerase options", () => {
  it("proofreading weakens 3'-mismatch discrimination", () => {
    const t = body(ex.template);
    const i = t.indexOf(reverseComplement(ex.reverse));
    // 3'-terminal mismatch in the reverse site
    const v = t.slice(0, i) + (t[i] === "A" ? "C" : "A") + t.slice(i + 1);
    const yieldOf = (polymeraseId: string) =>
      simulate({ ...base, template: v, polymeraseId }).products.find(
        (p) => p.kind === "target",
      )!.product!.rev.extensionFactor;
    expect(yieldOf("taq")).toBeLessThan(0.1);
    expect(yieldOf("pfu")).toBeGreaterThan(0.4);
  });

  it("hot-start can be set independently of the enzyme", () => {
    const dimers = (hotStart?: boolean) =>
      simulate({ ...base, templateAmount: 0, hotStart }).kineticsInput!.reaction
        .hotStart;
    expect(dimers()).toBe(false);
    expect(dimers(true)).toBe(true);
  });
});

describe("tailed-primer warnings", () => {
  const tailed = (over: Partial<SimulationInput> = {}) =>
    simulate({
      ...base,
      templateAmount: 1e5,
      forward: "CCGGAATTC" + ex.forward,
      reverse: "CGCGGATCC" + ex.reverse,
      ...over,
    });
  it("are not errors when the product amplifies", () => {
    const r = tailed({ protocol: { ...DEFAULT_PROTOCOL, annealC: 68 } });
    expect(r.products.find((p) => p.kind === "target")!.massNg).toBeGreaterThan(
      50,
    );
    expect(
      r.warnings.some((w) => w.level === "error" && /tail/.test(w.text)),
    ).toBe(false);
  });
  it("judge annealing and Tm match on the template-binding parts", () => {
    const r = tailed({ reverse: ex.reverse });
    expect(r.warnings.some((w) => /differ by/.test(w.text))).toBe(false);
    expect(
      r.warnings.some((w) => /below the lower primer Tm/.test(w.text)),
    ).toBe(false);
    expect(r.primers![0]!.bindingTm).toBeDefined();
  });
});

describe("primer dimers from the extendable 3' helix", () => {
  it("a bulged structure does not seed a dominant dimer", () => {
    const r = simulate({
      ...base,
      templateAmount: 1e5,
      forward: "ACACTCTTTCCCTACACGACGCTCTTCCGATCT" + ex.forward,
      reverse: "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT" + ex.reverse,
    });
    const dimerNg = r.products
      .filter((p) => p.kind === "primer-dimer")
      .reduce((s, p) => s + p.massNg, 0);
    expect(dimerNg).toBeLessThan(10);
  });

  it("the dimer product is the 3'-paired primer extended across its partner", async () => {
    const { extendableDimer } = await import(
      "../../utils/pcr/thermo/structure"
    );
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    const a = "GGTTTCAGCATGCACGTAC";
    const b = "TTTTTTGTACGTGCATG"; // pairs a's 3' end over its last 11 nt
    const d = extendableDimer(a, b, DEFAULT_SALT)!;
    expect(d.run).toBeGreaterThanOrEqual(11);
    expect(d.sequence.startsWith(d.extended === 0 ? a : b)).toBe(true);
    expect(d.sequence).toBe(a + "AAAAAA");
  });
});

describe("multiplex advice", () => {
  it("points at the weak pair's own annealing problem", () => {
    const r = duplex({
      template: mix(0.5),
      templateAmount: 1e5,
      extraPairs: [
        {
          name: "GAPDH",
          forward: gapdh.forward.slice(-15),
          reverse: gapdh.reverse.slice(-15),
        },
      ],
    });
    const w = r.warnings.find((x) => /Multiplex imbalance/.test(x.text));
    expect(w).toBeDefined();
    expect(w!.text).toMatch(/own priming problem/);
    expect(w!.text).not.toMatch(/\d{5,}×/);
  });
});

describe("mechanism warnings follow the simulated outcome", () => {
  const hot = (templateAmount: number, annealC = 70) =>
    simulate({
      ...base,
      templateAmount,
      protocol: { ...DEFAULT_PROTOCOL, annealC },
    });
  const anneal = (r: ReturnType<typeof simulate>) =>
    r.warnings.find((w) => w.topic === "anneal")!;
  it("an annealing problem is an error only when the target really fails", () => {
    const low = hot(1e4);
    expect(low.products.find((p) => p.kind === "target")!.massNg).toBeLessThan(
      1,
    );
    expect(anneal(low).level).toBe("error");
    expect(anneal(low).text).toMatch(/In this run the target reaches/);
    const high = hot(1e7, 67);
    const m = high.products.find((p) => p.kind === "target")!.massNg;
    expect(m).toBeGreaterThan(5);
    expect(anneal(high).level).not.toBe("error");
  });

  it("tailed primers get no annealing error once the full primer binds", () => {
    const t = body(ex.template);
    const i = t.indexOf(ex.forward);
    const r = simulate({
      ...base,
      templateAmount: 1e3,
      forward:
        "TAATACGACTCACTATAGGG" +
        t.slice(i + ex.forward.length - 16, i + ex.forward.length),
      reverse: "GCGGATCC" + ex.reverse.slice(-17),
      protocol: { ...DEFAULT_PROTOCOL, annealC: 60, cycles: 35 },
    });
    expect(
      r.warnings.some((w) => w.topic === "anneal" && w.level === "error"),
    ).toBe(false);
  });

  it("DMSO opens template structure at a primer site", async () => {
    const { siteAccessibility } = await import("../../utils/pcr/template");
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    const strand = "ACGT" + "GCGCCGGCGG" + "TTTT" + "CCGCCGGCGC" + "ACGTACGT";
    const open = (dmsoPct: number) =>
      siteAccessibility(strand, 4, 14, 58, { ...DEFAULT_SALT, dmsoPct }).open;
    expect(open(5)).toBeGreaterThan(open(0));
    expect(open(10)).toBeGreaterThan(open(5));
  });
});

describe("warning hygiene", () => {
  it("one primer-dimer note, no product notes on a no-template control", () => {
    const r = simulate({
      ...base,
      templateAmount: 0,
      forward: "ACGTACGTAAACCCGGGTTT",
      reverse: "TTTAAACCCGGGTTTACGTA",
    });
    expect(
      r.warnings.filter((w) => /^Primer dimers? expected/.test(w.text)),
    ).toHaveLength(1);
    expect(r.warnings.some((w) => /untemplated 3' A/.test(w.text))).toBe(false);
  });

  it("flags touchdown cycles spent far above the binding Tm", () => {
    const r = simulate({
      ...base,
      protocol: {
        ...DEFAULT_PROTOCOL,
        annealC: 55,
        touchdown: { startC: 72, stepC: 1, everyCycles: 1 },
      },
    });
    expect(
      r.warnings.some((w) =>
        /touchdown cycles anneal more than 3 °C above/.test(w.text),
      ),
    ).toBe(true);
  });
});

describe("outcome reconciliation names the real cause", () => {
  const F = "TCAGTCAGTCCAGGCGCC";
  const R = "TTCAGTCAGACTGGCGCC";
  const t =
    filler(100, 1) + F + filler(200, 2) + reverseComplement(R) + filler(100, 3);
  it("blames primer dimers, not a mild mechanism, when dimers take the reaction", () => {
    const r = simulate({
      ...base,
      template: t,
      forward: F,
      reverse: R,
      templateAmount: 10,
    });
    const errors = r.warnings.filter((w) => w.level === "error");
    expect(errors.some((w) => /outcompetes the target/.test(w.text))).toBe(
      true,
    );
    expect(errors.some((w) => w.topic === "structure")).toBe(false);
  });

  it("drops mild mechanism warnings to info when the yield is full", () => {
    const r = simulate({
      ...base,
      template: t,
      forward: F,
      reverse: R,
      templateAmount: 1e4,
    });
    expect(r.products.find((p) => p.kind === "target")!.massNg).toBeGreaterThan(
      50,
    );
    for (const w of r.warnings.filter((x) => x.topic && (x.loss ?? 1) < 0.3))
      expect(w.level).toBe("info");
  });

  it("keeps a borderline denaturation at warn and names the outcome", async () => {
    const { QPCR_PRESET } = await import("../../utils/pcr/simulate");
    const r = simulate({
      ...base,
      protocol: QPCR_PRESET.protocol,
      volumeUl: 20,
      primerUm: 0.3,
      units: 0.5,
      mgMm: 8,
      realTime: true,
    });
    const d = r.warnings.find((w) => w.topic === "denature")!;
    expect(d.borderline).toBe(true);
    expect(d.level).toBe("warn");
    expect(d.text).toMatch(/would give no Cq/);
  });

  it("one dimer note in the main list when the dimer product is reported", () => {
    const r = simulate({
      ...base,
      template: t,
      forward: F,
      reverse: R,
      templateAmount: 10,
    });
    expect(
      r.warnings.some((w) => /pair (with itself )?at a 3' end/.test(w.text)),
    ).toBe(false);
    expect(r.primers![0]!.warnings.some((w) => /3' end/.test(w.text))).toBe(
      true,
    );
  });
});

describe("final-check repros", () => {
  const F = "TCAGTCAGTCCAGGCGCC";
  const R = "TTCAGTCAGACTGGCGCC";
  const t =
    filler(100, 1) + F + filler(200, 2) + reverseComplement(R) + filler(100, 3);
  it("a short extension is blamed on the extension, not on dimers", () => {
    const r = simulate({
      ...base,
      template: t,
      forward: F,
      reverse: R,
      protocol: { ...DEFAULT_PROTOCOL, extendS: 2 },
    });
    const ext = r.warnings.find((w) => w.topic === "extension");
    if (r.products.find((p) => p.kind === "target")!.massNg < 1)
      expect(ext!.level).toBe("error");
    expect(r.warnings.some((w) => /outcompetes the target/.test(w.text))).toBe(
      false,
    );
  });

  it("an end-point band on a gel is not called a detection failure", () => {
    const r = simulate({
      ...base,
      protocol: {
        ...DEFAULT_PROTOCOL,
        annealC: 55,
        touchdown: { startC: 72, stepC: 1, everyCycles: 1 },
      },
    });
    expect(r.warnings.some((w) => /no Cq/.test(w.text))).toBe(false);
  });

  it("reaction-wide notes get one outcome sentence per pair", () => {
    const r = duplex({
      template: mix(0.5),
      templateAmount: 1e3,
      inhibitorActivity: 0.05,
    });
    const inh = r.warnings.find((w) => w.topic === "inhibitor")!;
    expect((inh.text.match(/In this run/g) ?? []).length).toBeLessThanOrEqual(
      1,
    );
  });
});
