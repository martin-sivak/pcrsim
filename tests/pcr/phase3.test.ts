import { describe, expect, it } from "vitest";
import {
  chimeraFraction,
  doublings,
  errorSummary,
} from "../../utils/pcr/fidelity";
import {
  POLYMERASES,
  competitiveTheta,
  extensionCompletion,
} from "../../utils/pcr/kinetics";
import {
  binomial,
  freeMgTwoLigands,
  mulberry32,
  poisson,
} from "../../utils/pcr/math";
import { EXAMPLES } from "../../utils/pcr/examples";
import { parseTemplates } from "../../utils/pcr/sequence";
import {
  DEFAULT_PROTOCOL,
  simulate,
  type SimulationInput,
} from "../../utils/pcr/simulate";
import {
  denatureFraction,
  domainTm,
  integrityFraction,
  longDuplexTm,
  wetmurTm,
  siteAccessibility,
  structurePause,
} from "../../utils/pcr/template";
import { DEFAULT_SALT, freeMg } from "../../utils/pcr/thermo/nn";

const ex = EXAMPLES[0]!;
const base: SimulationInput = {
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
};
const run = (
  over: Partial<SimulationInput> = {},
  protocol: Partial<typeof DEFAULT_PROTOCOL> = {},
) =>
  simulate({
    ...base,
    ...over,
    protocol: { ...DEFAULT_PROTOCOL, ...protocol },
  });
const target = (r: ReturnType<typeof simulate>) =>
  r.products.find((p) => p.kind === "target")!;

function rnd(n: number, seed: number, gc = 0.5) {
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
}

describe("math helpers", () => {
  it("Poisson and binomial samplers have the right means", () => {
    const r = mulberry32(1);
    let sp = 0;
    let sb = 0;
    for (let i = 0; i < 4000; i++) {
      sp += poisson(3, r);
      sb += binomial(40, 0.25, r);
    }
    expect(sp / 4000).toBeCloseTo(3, 1);
    expect(sb / 4000).toBeCloseTo(10, 0);
  });

  it("two-ligand free Mg reduces to the one-ligand Owczarzy solution", () => {
    const one = freeMg(1.5e-3, 0.8e-3);
    const two = freeMgTwoLigands(1.5e-3, 0.8e-3, 3e4, 0, 1e5);
    expect(two).toBeCloseTo(one, 9);
    expect(freeMgTwoLigands(1.5e-3, 0.8e-3, 3e4, 0.2e-3, 1e5)).toBeLessThan(
      one,
    );
  });
});

describe("template features", () => {
  it("closed-form long-duplex Tm follows polymer data in Na+ and rises with GC", () => {
    const ssc = { ...DEFAULT_SALT, mgMm: 0, dntpMm: 0, monovalentMm: 195 };
    // Marmur & Doty 1962 in 0.195 M Na+ (no length term for very long DNA)
    expect(longDuplexTm(0.5, 1e9, ssc)).toBeCloseTo(69.3 + 41 * 0.5, 0);
    const na50 = { ...DEFAULT_SALT, mgMm: 0, dntpMm: 0, monovalentMm: 50 };
    expect(
      Math.abs(longDuplexTm(0.5, 250, na50) - wetmurTm(0.5, 250, 0.05)),
    ).toBeLessThan(1.5);
    expect(longDuplexTm(0.7, 250, na50)).toBeGreaterThan(
      longDuplexTm(0.5, 250, na50),
    );
  });

  it("GC-rich domains melt incompletely at 95 °C", () => {
    const gcRich = rnd(300, 3, 0.85);
    const normal = rnd(300, 3, 0.5);
    expect(domainTm(gcRich, DEFAULT_SALT)).toBeGreaterThan(
      domainTm(normal, DEFAULT_SALT) + 10,
    );
    expect(
      denatureFraction(domainTm(normal, DEFAULT_SALT), 95),
    ).toBeGreaterThan(0.99);
    expect(denatureFraction(domainTm(gcRich, DEFAULT_SALT), 95)).toBeLessThan(
      0.05,
    );
  });

  it("a strong template hairpin over a site competes with the primer", () => {
    const stem = "GCGCCGGCGG";
    const strand = rnd(30, 1) + stem + "TTTT" + "CCGCCGGCGC" + rnd(30, 2);
    const s = siteAccessibility(strand, 30, 50, 58, DEFAULT_SALT);
    expect(s.dG).not.toBeNull();
    expect(s.open).toBeLessThan(0.01);
    // weak structure barely changes occupancy for a strongly binding primer
    expect(competitiveTheta(0.99, 0.5)).toBeGreaterThan(0.97);
    expect(competitiveTheta(0.99, 1e-4)).toBeLessThan(0.02);
  });

  it("stable hairpins inside the amplicon stall the polymerase", () => {
    const hp = "GCGCCGGCGGCCGCGC" + "TTTT" + "GCGCGGCCGCCGGCGC";
    const plain = structurePause(rnd(200, 9), 72, DEFAULT_SALT, 60).seconds;
    const blocked = structurePause(
      rnd(80, 9) + hp + rnd(80, 10),
      72,
      DEFAULT_SALT,
      60,
    ).seconds;
    expect(plain).toBeLessThan(1);
    expect(blocked).toBeGreaterThan(60);
  });

  it("template integrity is exp(−L/S)", () => {
    expect(integrityFraction(250)).toBe(1);
    expect(integrityFraction(300, 300)).toBeCloseTo(Math.exp(-1), 9);
  });
});

describe("polymerases and extension", () => {
  it("presets carry Potapov & Ong 2017 error rates", () => {
    const rate = (id: string) =>
      POLYMERASES.find((p) => p.id === id)!.errorRate;
    expect(rate("taq")).toBe(1.8e-4);
    expect(rate("pfu")).toBe(5.1e-6);
    expect(rate("hifi")).toBe(3.9e-6);
  });

  it("processivity roughly reproduces protocol guidance: Taq ~1 min/kb, fusion ~30 s/kb", () => {
    const taq = POLYMERASES.find((p) => p.id === "taq")!;
    const hifi = POLYMERASES.find((p) => p.id === "hifi")!;
    const c = (pol: typeof taq, s: number) =>
      extensionCompletion(1000, s, pol.rateNtPerS, pol.processivityNt);
    expect(c(taq, 60)).toBeGreaterThan(0.95);
    expect(c(taq, 30)).toBeLessThan(0.5);
    // 95 % completion needs ~35 s/kb with the ±30 % rate spread
    expect(c(hifi, 30)).toBeGreaterThan(0.9);
    expect(c(hifi, 36)).toBeGreaterThan(0.95);
    expect(c(hifi, 15)).toBeLessThan(0.95);
  });

  it("a proofreading enzyme gives far more error-free product", () => {
    const taq = target(run());
    const hifi = target(run({ polymeraseId: "hifi", units: 1 }));
    expect(taq.errorFree!).toBeLessThan(0.7);
    expect(hifi.errorFree!).toBeGreaterThan(0.95);
  });
});

describe("fidelity and chimeras", () => {
  it("uses the f = n·e/2 convention", () => {
    const e = errorSummary(1000, 20, 1e-4);
    expect(e.mutationsPerMolecule).toBeCloseTo(1, 9);
    expect(e.errorFree).toBeCloseTo(Math.exp(-1), 9);
    expect(doublings(1024, 1)).toBeCloseTo(10, 9);
  });

  it("chimera fraction scales with span, doublings and mix, capped at 50 %", () => {
    expect(chimeraFraction(100, 20, 1e-4, 0.5)).toBeCloseTo(0.1, 9);
    expect(chimeraFraction(100, 20, 1e-4, 0.1)).toBeCloseTo(0.036, 9);
    expect(chimeraFraction(1e5, 30, 1e-4, 0.5)).toBe(0.5);
  });

  it("parses template mixtures with fractions", () => {
    const t = parseTemplates(">a fraction=0.75\nACGTACGT\n>b\nACGTTCGT");
    expect(t.records.map((r) => r.fraction)).toEqual([0.75, 0.25]);
    expect(t.records[0]!.name).toBe("a");
  });

  it("predicts chimeras between two variant templates", () => {
    const seq = ex.template.split("\n").slice(1).join("");
    const mut =
      seq.slice(0, 520) +
      (seq[520] === "A" ? "G" : "A") +
      seq.slice(521, 690) +
      (seq[690] === "C" ? "T" : "C") +
      seq.slice(691);
    const r = run({ template: `>wt\n${seq}\n>var\n${mut}` });
    expect(r.products.filter((p) => p.kind === "target")).toHaveLength(2);
    expect(r.chimeras).toHaveLength(1);
    expect(r.chimeras![0]!.spanBp).toBe(170);
    expect(r.chimeras![0]!.fraction).toBeGreaterThan(0.01);
    // fewer cycles → fewer doublings → fewer chimeras
    const short = run(
      { template: `>wt\n${seq}\n>var\n${mut}`, templateAmount: 1e6 },
      { cycles: 20 },
    );
    expect(short.chimeras![0]!.fraction).toBeLessThan(r.chimeras![0]!.fraction);
  });
});

describe("whole-reaction effects", () => {
  it("degraded template delays Ct", () => {
    expect(run({ templateFragmentBp: 200 }).kinetics!.ct!).toBeGreaterThan(
      run().kinetics!.ct! + 1,
    );
  });

  it("inhibitors lower efficiency", () => {
    expect(target(run({ inhibitorActivity: 0.2 })).massNg).toBeLessThan(
      target(run()).massNg / 2,
    );
  });

  it("GC-rich target fails at 95 °C and improves with DMSO", () => {
    const F = "GGCGACGGCAGCGGCTCCGA";
    const R = "CGGCCGCTCCGCCTCCGTCA";
    const t =
      rnd(200, 1) +
      F +
      rnd(300, 3, 0.78) +
      "TGACGGAGGCGGAGCGGCCG" +
      rnd(200, 2);
    const plain = run({ template: t, forward: F, reverse: R }, { annealC: 66 });
    const dmso = run(
      { template: t, forward: F, reverse: R, dmsoPct: 5 },
      { annealC: 66, denatureC: 98 },
    );
    expect(target(dmso).massNg).toBeGreaterThan(10 * target(plain).massNg);
  });

  it("tracks pyrophosphate and free Mg2+", () => {
    const c = run({ templateAmount: 1e6 }, { cycles: 40 }).kinetics!.cycles;
    expect(c.at(-1)!.ppiUm).toBeGreaterThan(0);
    expect(c.at(-1)!.mgFreeMm).toBeLessThan(c[0]!.mgFreeMm);
  });
});

describe("temperature-dependent extension (Innis et al. 1988)", () => {
  it("reproduces the measured Taq rates", async () => {
    const { rateAt, POLYMERASES: P } = await import("../../utils/pcr/kinetics");
    const taq = P[0]!;
    expect(rateAt(taq, 70)).toBeCloseTo(60, 6);
    expect(rateAt(taq, 55)).toBeCloseTo(24, 6);
    expect(rateAt(taq, 37)).toBeCloseTo(1.5, 6);
    expect(rateAt(taq, 22)).toBeCloseTo(0.25, 6);
    expect(rateAt(taq, 60)).toBeGreaterThan(24);
    expect(rateAt(taq, 60)).toBeLessThan(60);
  });

  it("long products need more time in two-step cycling at 60 °C", () => {
    const at72 = run({}, { extendC: 72, extendS: 15 }).kinetics!.amplicons[0]!
      .extensionCompletion;
    const at60 = run({}, { extendC: 60, extendS: 15 }).kinetics!.amplicons[0]!
      .extensionCompletion;
    expect(at60).toBeLessThan(at72);
  });
});
