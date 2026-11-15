import { describe, expect, it } from "vitest";
import {
  POLYMERASES,
  extensionCompletion,
  inactivationRate,
  phi,
} from "../../utils/pcr/kinetics";
import { EXAMPLES } from "../../utils/pcr/examples";
import {
  DEFAULT_PROTOCOL,
  simulate,
  type SimulationInput,
} from "../../utils/pcr/simulate";
import { reverseComplement } from "../../utils/pcr/sequence";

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
const targetOf = (r: ReturnType<typeof simulate>) =>
  r.products.find((p) => p.kind === "target")!;

describe("building blocks", () => {
  it("normal CDF", () => {
    expect(phi(0)).toBeCloseTo(0.5, 6);
    expect(phi(1.96)).toBeCloseTo(0.975, 3);
    expect(phi(-1.96)).toBeCloseTo(0.025, 3);
  });

  it("extension completion falls when the product outgrows the extension time", () => {
    const v = 60;
    expect(extensionCompletion(500, 30, v)).toBeGreaterThan(0.99);
    expect(extensionCompletion(1800, 30, v)).toBeCloseTo(0.5, 2);
    expect(extensionCompletion(5000, 30, v)).toBeLessThan(0.01);
  });

  it("Taq half-life matches Lawyer 1993 at 95 and 97.5 °C", () => {
    const taq = POLYMERASES[0]!;
    expect(Math.LN2 / inactivationRate(taq, 95)).toBeCloseTo(40, 6);
    expect(Math.LN2 / inactivationRate(taq, 97.5)).toBeCloseTo(9, 6);
  });
});

describe("amplification", () => {
  it("amplifies the example target with high early efficiency", () => {
    const r = run();
    const k = r.kinetics!;
    expect(k.amplicons[0]!.earlyEfficiency).toBeGreaterThan(0.9);
    expect(k.amplicons[0]!.earlyEfficiency).toBeLessThanOrEqual(1);
    expect(k.ct).not.toBeNull();
  });

  it("shifts Ct by ~3.3–3.6 cycles per 10× dilution", () => {
    const cts = [1e3, 1e4, 1e5, 1e6].map(
      (n) => run({ templateAmount: n }).kinetics!.ct!,
    );
    for (let i = 1; i < cts.length; i++) {
      const d = cts[i - 1]! - cts[i]!;
      expect(d).toBeGreaterThan(3.2);
      expect(d).toBeLessThan(3.7);
    }
  });

  it("plateaus: 100× more template gives far less than 100× more product", () => {
    const lo = targetOf(run({ templateAmount: 1e5 }, { cycles: 40 })).massNg;
    const hi = targetOf(run({ templateAmount: 1e7 }, { cycles: 40 })).massNg;
    expect(hi / lo).toBeLessThan(2);
  });

  it("signal is non-decreasing and resources are non-increasing", () => {
    const c = run({}, { cycles: 40 }).kinetics!.cycles;
    for (let i = 1; i < c.length; i++) {
      expect(c[i]!.signal).toBeGreaterThanOrEqual(c[i - 1]!.signal);
      expect(c[i]!.dntpFraction).toBeLessThanOrEqual(c[i - 1]!.dntpFraction);
      expect(c[i]!.enzymeActivity).toBeLessThan(c[i - 1]!.enzymeActivity);
      c[i]!.primerFraction.forEach((p, j) =>
        expect(p).toBeLessThanOrEqual(c[i - 1]!.primerFraction[j]!),
      );
    }
  });

  it("consumes one primer per new strand", () => {
    const r = run({ templateAmount: 1e6 });
    const last = r.kinetics!.cycles.at(-1)!;
    const nPrimer0 = 0.5e-6 * 50e-6 * 6.02214076e23;
    const usedF = (1 - last.primerFraction[0]!) * nPrimer0;
    const strands = 2 * targetOf(r).copies;
    // template-derived long products also use a few primers
    expect(usedF).toBeGreaterThan(0.45 * strands);
    expect(usedF).toBeLessThan(0.55 * strands + 1e4);
  });

  it("yield falls as annealing temperature rises above Tm", () => {
    const masses = [56, 62, 65, 68].map(
      (t) => targetOf(run({}, { annealC: t })).massNg,
    );
    for (let i = 1; i < masses.length; i++)
      expect(masses[i]).toBeLessThanOrEqual(masses[i - 1]! * 1.001);
    expect(masses.at(-1)!).toBeLessThan(masses[0]! / 100);
  });

  it("longer extension rescues a long product", () => {
    const short = targetOf(run({}, { extendS: 2 })).massNg;
    const long = targetOf(run({}, { extendS: 30 })).massNg;
    expect(long).toBeGreaterThan(10 * short);
  });

  it("low free Mg2+ lowers yield", () => {
    expect(targetOf(run({ mgMm: 0.9 })).massNg).toBeLessThan(
      targetOf(run()).massNg / 10,
    );
  });

  it("thermostable enzyme loses less activity", () => {
    const taq = run({}, { cycles: 40 }).kinetics!.cycles.at(-1)!.enzymeActivity;
    const hifi = run(
      { polymeraseId: "hifi", units: 1 },
      { cycles: 40 },
    ).kinetics!.cycles.at(-1)!.enzymeActivity;
    expect(hifi).toBeGreaterThan(taq);
  });
});

describe("artefacts", () => {
  it("forms primer dimers from 3'-complementary primers without template", () => {
    const r = run(
      {
        forward: "ACGTACGTAAACCCGGGTTT",
        reverse: "TTTAAACCCGGGTTTACGTA",
        templateAmount: 0,
      },
      { cycles: 40 },
    );
    const dimers = r.products.filter((p) => p.kind === "primer-dimer");
    expect(dimers.length).toBeGreaterThan(0);
    expect(Math.max(...dimers.map((d) => d.massNg))).toBeGreaterThan(10);
  });

  it("does not form visible dimers from the validated example primers", () => {
    const r = run({ templateAmount: 0 }, { cycles: 40 });
    const mass = r.products
      .filter((p) => p.kind === "primer-dimer")
      .reduce((s, p) => s + p.massNg, 0);
    expect(mass).toBeLessThan(1);
  });

  it("off-target product from a mismatched site grows at low annealing temperature", () => {
    // Exact target, plus a second reverse site with mismatches 3 and 7 nt from the 3' end
    const F = ex.forward;
    const Rv = ex.reverse;
    const flip = (c: string) => (c === "A" ? "C" : "A");
    const n = Rv.length;
    const mm = [...Rv]
      .map((c, i) => (i === n - 4 || i === n - 8 ? flip(c) : c))
      .join("");
    const filler = (n: number, seed: number) => {
      let x = seed;
      let s = "";
      for (let i = 0; i < n; i++) {
        x = (x * 1103515245 + 12345) % 2 ** 31;
        s += "ACGT"[(x >> 16) & 3];
      }
      return s;
    };
    const t =
      filler(100, 1) +
      F +
      filler(200, 2) +
      reverseComplement(Rv) +
      filler(300, 3) +
      reverseComplement(mm) +
      filler(100, 4);
    const off = (annealC: number) =>
      run({ template: t }, { annealC }).products.find(
        (p) => p.kind === "off-target" && p.length === 563,
      )!.massNg;
    expect(off(50)).toBeGreaterThan(5 * off(64));
  });
});

describe("inhibitor shifts quoted on the page", () => {
  it("match the model for the ACTB example in the qPCR preset", async () => {
    const { INHIBITOR_SHIFTS } = await import("../../utils/pcr/benchmarks");
    const { simulate, QPCR_PRESET } = await import("../../utils/pcr/simulate");
    const { EXAMPLES } = await import("../../utils/pcr/examples");
    const ex = EXAMPLES[0]!;
    const ct = (inhibitorActivity: number) =>
      simulate({
        template: ex.template,
        forward: ex.forward,
        reverse: ex.reverse,
        circular: false,
        templateAmount: 1e4,
        templateUnit: "copies",
        protocol: QPCR_PRESET.protocol,
        volumeUl: QPCR_PRESET.volumeUl,
        primerUm: QPCR_PRESET.primerUm,
        dntpUm: 200,
        mgMm: 3,
        monovalentMm: 50,
        polymeraseId: "taq",
        units: 0.5,
        inhibitorActivity,
      }).kinetics!.ct;
    const c0 = ct(1)!;
    for (const { activity, shift } of INHIBITOR_SHIFTS) {
      const c = ct(activity);
      if (shift == null) expect(c).toBeNull();
      else expect(Math.abs(c! - c0 - shift)).toBeLessThan(0.02);
    }
  });
});

describe("dimer NTC Cq quoted on the page", () => {
  it("matches the model for the named pair and conditions", async () => {
    const { DIMER_NTC } = await import("../../utils/pcr/benchmarks");
    const { simulate, QPCR_PRESET } = await import("../../utils/pcr/simulate");
    const { EXAMPLES } = await import("../../utils/pcr/examples");
    const ntc = (hotStart: boolean) =>
      simulate({
        template: EXAMPLES[0]!.template,
        forward: "ACGTACGTAAACCCGGGTTT",
        reverse: "TTTAAACCCGGGTTTACGTA",
        circular: false,
        templateAmount: 0,
        templateUnit: "copies",
        protocol: QPCR_PRESET.protocol,
        volumeUl: QPCR_PRESET.volumeUl,
        primerUm: QPCR_PRESET.primerUm,
        dntpUm: 200,
        mgMm: 3,
        monovalentMm: 50,
        polymeraseId: "taq",
        units: 0.5,
        hotStart,
      }).kinetics!.ct!;
    expect(Math.abs(ntc(false) - DIMER_NTC.cold)).toBeLessThan(0.02);
    expect(Math.abs(ntc(true) - DIMER_NTC.hotStart)).toBeLessThan(0.02);
  });
});
