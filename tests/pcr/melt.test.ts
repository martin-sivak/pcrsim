import { describe, expect, it } from "vitest";
import {
  findPeaks,
  fractionPaired,
  meltCurve,
  midpointTm,
  separationTm,
} from "../../utils/pcr/melt";
import { gcFraction } from "../../utils/pcr/sequence";
import { longDuplexTm } from "../../utils/pcr/template";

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
const salt = { monovalentMm: 50, mgMm: 3, dntpMm: 0.8, oligoNm: 300 };
const mainPeak = (seq: string, s = salt) =>
  meltCurve(seq, s)
    .peaks.slice()
    .sort((a, b) => b.height - a.height)[0]!.t;

describe("melt model", () => {
  it("is fully paired when cold and melted when hot", () => {
    const s = rnd(200, 1);
    expect(fractionPaired(s, 40, salt)).toBeGreaterThan(0.999);
    expect(fractionPaired(s, 99, salt)).toBeLessThan(0.01);
  });

  it("melting temperature rises with GC content and salt", () => {
    expect(mainPeak(rnd(250, 3, 0.65))).toBeGreaterThan(
      mainPeak(rnd(250, 3, 0.4)) + 5,
    );
    const lowSalt = { monovalentMm: 20, mgMm: 0, dntpMm: 0, oligoNm: 300 };
    const s = rnd(250, 5);
    expect(mainPeak(s)).toBeGreaterThan(mainPeak(s, lowSalt) + 3);
  });

  it("agrees with the closed-form long-duplex Tm within 3.5 °C (cross-check)", () => {
    for (const [L, gc, seed] of [
      [100, 0.4, 2],
      [250, 0.5, 3],
      [500, 0.45, 5],
      [250, 0.3, 8],
      [250, 0.7, 9],
    ] as const) {
      const seq = rnd(L, seed, gc);
      expect(
        Math.abs(mainPeak(seq) - longDuplexTm(gcFraction(seq), L, salt)),
      ).toBeLessThan(3.5);
    }
  });

  it("matches the Marmur–Doty relation for long DNA in 0.195 M Na+ within 2 °C", () => {
    // Marmur & Doty 1962: Tm = 69.3 + 0.41·%GC in 0.15 M NaCl + 0.015 M citrate
    const ssc = { monovalentMm: 195, mgMm: 0, dntpMm: 0, oligoNm: 300 };
    for (const gc of [0.4, 0.5, 0.6]) {
      const s = rnd(2000, 21, gc);
      const pct = gcFraction(s) * 100;
      // Marmur–Doty Tm is the absorbance midpoint (half the base pairs open)
      const d = midpointTm(s, ssc) - (69.3 + 0.41 * pct);
      expect(Math.abs(d)).toBeLessThan(2);
    }
  });

  it("resolves separate domains in a product with an AT-rich and a GC-rich half", () => {
    const bi = rnd(150, 11, 0.3) + rnd(150, 12, 0.75);
    const peaks = meltCurve(bi, salt).peaks;
    expect(peaks.length).toBeGreaterThanOrEqual(2);
    expect(peaks.at(-1)!.t - peaks[0]!.t).toBeGreaterThan(8);
  });

  it("short duplexes melt lower than the amplicon and depend on concentration", () => {
    const dimer = rnd(40, 7);
    const amp = rnd(250, 3);
    expect(mainPeak(dimer)).toBeLessThan(mainPeak(amp));
    const lo = meltCurve(dimer, salt, { strandM: 1e-10 }).peaks[0]!.t;
    const hi = meltCurve(dimer, salt, { strandM: 1e-7 }).peaks[0]!.t;
    expect(hi).toBeGreaterThan(lo);
  });

  it("DMSO lowers the melt by ~0.75 °C per percent", () => {
    const s = rnd(200, 4);
    const d = mainPeak(s) - mainPeak(s, { ...salt, dmsoPct: 4 } as typeof salt);
    expect(d).toBeGreaterThan(2.5);
    expect(d).toBeLessThan(3.5);
  });

  it("finds interpolated peaks", () => {
    const t = [80, 81, 82, 83, 84];
    const p = findPeaks(t, [0, 1, 3, 1, 0]);
    expect(p).toHaveLength(1);
    expect(p[0]!.t).toBeCloseTo(82, 6);
  });
});

describe("streaming solver for genomes", async () => {
  const { encodeStacks, pairedFractionLong, meltState } = await import(
    "../../utils/pcr/melt"
  );
  it("matches the full forward–backward solution on a 2 kb duplex", () => {
    // compared while the strands are still associated (the streaming solver
    // has no strand-separation term; irrelevant for megabase genomes)
    const s = rnd(2000, 31, 0.5);
    for (const t of [80, 86, 88, 89, 90]) {
      // meltState includes the (negligible) strand-separation term; compare
      // with its paired fraction conditional on being bound
      const full = meltState(s, t, salt, { strandM: 1 });
      const stream = pairedFractionLong(encodeStacks(s), t, salt);
      expect(full.bound).toBeGreaterThan(0.99);
      expect(Math.abs(stream - full.paired / full.bound)).toBeLessThan(1e-4);
    }
  });
});

describe("salt dependence of long-DNA melting", async () => {
  const { longDuplexTm } = await import("../../utils/pcr/template");
  const { meltCurve } = await import("../../utils/pcr/melt");
  const tm = (gc: number, mon: number, mgFree: number) =>
    longDuplexTm(gc, 1e9, {
      monovalentMm: mon,
      mgMm: 0,
      dntpMm: 0,
      oligoNm: 1,
      mgFreeMm: mgFree,
    });

  it("rises monotonically with free Mg2+ at every GC content", () => {
    for (const gc of [0.2, 0.5, 0.8, 1]) {
      const mg = [0, 0.1, 0.2, 0.5, 1, 2, 5, 10].map((m) => tm(gc, 50, m));
      for (let i = 1; i < mg.length; i++)
        expect(mg[i]).toBeGreaterThan(mg[i - 1]!);
    }
  });

  it("rises monotonically with monovalent ions, with or without Mg2+", () => {
    for (const mgFree of [0, 1]) {
      const mon = [10, 20, 50, 100, 200].map((m) => tm(0.5, m, mgFree));
      for (let i = 1; i < mon.length; i++)
        expect(mon[i]).toBeGreaterThan(mon[i - 1]!);
    }
  });

  it("has no step when Mg2+ crosses into the mixed-salt regime", () => {
    // free Mg 0.12 → 0.13 mM must change Tm only slightly
    expect(Math.abs(tm(0.5, 50, 0.13) - tm(0.5, 50, 0.12))).toBeLessThan(0.3);
  });

  it("melt peaks move up with Mg2+ for AT- and GC-rich products", () => {
    for (const gc of [0.35, 0.7]) {
      const s = rnd(300, 41, gc);
      const peak = (mg: number) => {
        const c = meltCurve(
          s,
          { monovalentMm: 50, mgMm: mg, dntpMm: 0, oligoNm: 1 },
          { tMin: 60, tMax: 115 },
        );
        return c.peaks.slice().sort((a, b) => b.height - a.height)[0]!.t;
      };
      expect(peak(5)).toBeGreaterThan(peak(0.5) + 1);
    }
  });
});

describe("free Mg2+ for long DNA", () => {
  it("has no step where Mg2+ crosses the dNTP concentration", async () => {
    const { separationTm } = await import("../../utils/pcr/melt");
    let x = 5;
    let s = "";
    for (let i = 0; i < 300; i++) {
      x = (x * 1103515245 + 12345) % 2 ** 31;
      s += "ACGT"[(x >> 16) & 3];
    }
    const tm = (mg: number) =>
      separationTm(s, { monovalentMm: 50, mgMm: mg, dntpMm: 0.8, oligoNm: 1 });
    expect(tm(0.81) - tm(0.8)).toBeLessThan(0.1);
    expect(tm(0.8)).toBeGreaterThan(tm(0.7));
  });

  it("static melt and kinetic free Mg2+ agree before synthesis starts", async () => {
    const { separationTm } = await import("../../utils/pcr/melt");
    const { freeMg } = await import("../../utils/pcr/thermo/nn");
    const seq =
      "GCGTACGATCGATCGGCTAGCTAGCATCGATGCATGCAGCTAGCTAGCTAGCATCG".repeat(4);
    const base = { monovalentMm: 50, mgMm: 1.5, dntpMm: 0.8, oligoNm: 1 };
    const kinetic = { ...base, mgFreeMm: freeMg(1.5e-3, 0.8e-3) * 1000 };
    expect(
      Math.abs(separationTm(seq, base) - separationTm(seq, kinetic)),
    ).toBeLessThan(0.01);
  });
});

describe("denaturation depends on product concentration", () => {
  const salt6 = { monovalentMm: 50, mgMm: 6, dntpMm: 0.8, oligoNm: 1 };

  it("separates more easily at low strand concentration", async () => {
    const { denatureLogK, separatedAt, domainTm } = await import(
      "../../utils/pcr/template"
    );
    const { simulate, DEFAULT_PROTOCOL } = await import(
      "../../utils/pcr/simulate"
    );
    const { EXAMPLES } = await import("../../utils/pcr/examples");
    const ex = EXAMPLES[0]!;
    const seq = simulate({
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
    }).products.find((p) => p.kind === "target")!.sequence!;
    const k = denatureLogK(seq, Math.round(domainTm(seq, salt6)), salt6);
    const at = [1e-14, 1e-12, 1e-10, 1e-8, 1e-6].map((m) => separatedAt(k, m));
    for (let i = 1; i < at.length; i++) expect(at[i]!).toBeLessThan(at[i - 1]!);
    expect(at[0]!).toBeGreaterThan(at[3]! + 0.05);
  });

  it("high Mg2+ delays and limits a product instead of abolishing it", async () => {
    const { simulate, DEFAULT_PROTOCOL } = await import(
      "../../utils/pcr/simulate"
    );
    const { EXAMPLES } = await import("../../utils/pcr/examples");
    const ex = EXAMPLES[0]!;
    const at = (mgMm: number) =>
      simulate({
        template: ex.template,
        forward: ex.forward,
        reverse: ex.reverse,
        circular: false,
        templateAmount: 1e5,
        templateUnit: "copies",
        protocol: DEFAULT_PROTOCOL,
        volumeUl: 50,
        primerUm: 0.5,
        dntpUm: 200,
        mgMm,
        monovalentMm: 50,
        polymeraseId: "taq",
        units: 1.25,
      }).products.find((p) => p.kind === "target")!.massNg;
    expect(at(6)).toBeGreaterThan(10);
    expect(at(6)).toBeLessThan(at(1.5));
  });
});

describe("two-strand mass action", () => {
  it("unpaired fraction solves K = (1 − u)/(u²C) and falls off as 1/√(KC)", async () => {
    const { unpairedFraction } = await import("../../utils/pcr/melt");
    for (const x of [1e-3, 0.5, 1, 10, 1e4]) {
      const u = unpairedFraction(Math.log(x));
      expect((1 - u) / (u * u)).toBeCloseTo(x, 6);
    }
    expect(unpairedFraction(Math.log(1e8)) * 1e4).toBeCloseTo(1, 3);
    expect(unpairedFraction(-50)).toBeCloseTo(1, 9);
  });
});
