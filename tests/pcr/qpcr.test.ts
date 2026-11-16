import { describe, expect, it } from "vitest";
import { EXAMPLES } from "../../utils/pcr/examples";
import {
  curveEfficiency,
  linearFit,
  thresholdCycle,
} from "../../utils/pcr/qpcr";
import { runAll, type RunRequest } from "../../utils/pcr/run";
import { QPCR_PRESET, type SimulationInput } from "../../utils/pcr/simulate";

const ex = EXAMPLES[0]!;
const seq = ex.template.split("\n").slice(1).join("");
// a 25-nt probe inside the ACTB amplicon (positions 477–726), between the primers
const PROBE = seq.slice(560, 585);
const input: SimulationInput = {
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
  mgMm: 1.5,
  monovalentMm: 50,
  polymeraseId: "taq",
  units: 0.5,
  fast: true,
};
const run = (
  over: Partial<SimulationInput> = {},
  q: RunRequest["qpcr"] = { chemistry: "sybr" },
) => runAll({ input: { ...input, ...over }, replicates: 0, qpcr: q }).qpcr!;

describe("Cq and efficiency helpers", () => {
  it("interpolates the threshold crossing in log space", () => {
    expect(thresholdCycle([0.1, 0.2, 0.4, 0.8, 1.6], 1)).toBeCloseTo(
      3 + Math.log(1.25) / Math.log(2),
      9,
    );
    expect(thresholdCycle([0.1, 0.2], 1)).toBeNull();
  });
  it("recovers the efficiency of an exponential curve", () => {
    const s = Array.from({ length: 30 }, (_, k) => 1e-6 * 1.9 ** k);
    expect(curveEfficiency(s, 1)).toBeCloseTo(0.9, 6);
  });
  it("fits a line", () => {
    const f = linearFit([
      [1, 3],
      [2, 5],
      [3, 7],
    ]);
    expect(f.slope).toBeCloseTo(2, 9);
    expect(f.intercept).toBeCloseTo(1, 9);
    expect(f.r2).toBeCloseTo(1, 9);
  });
});

describe("SYBR chemistry", () => {
  it("gives a standard curve with ~95–100 % efficiency for a validated assay", () => {
    const q = run(
      {},
      { chemistry: "sybr", dilution: { factor: 10, points: 5 } },
    );
    expect(q.cq).not.toBeNull();
    expect(q.standard!.slope!).toBeLessThan(-3.2);
    expect(q.standard!.slope!).toBeGreaterThan(-3.6);
    expect(q.standard!.r2!).toBeGreaterThan(0.99);
    // standard-curve and per-curve efficiency tell the same story
    expect(Math.abs(q.standard!.efficiency! - q.curveEfficiency!)).toBeLessThan(
      0.1,
    );
  });

  it("reports the linear range when carried-over inhibitor flattens the top of the curve", () => {
    const q = run(
      // strong inhibition: the undiluted well comes up later than the next
      { inhibitorActivity: 0.1, templateAmount: 1e6 },
      { chemistry: "sybr", dilution: { factor: 10, points: 6 } },
    );
    const pts = q.standard!.points;
    expect(pts[0]!.cq!).toBeGreaterThan(pts[1]!.cq!); // undiluted comes up later
    expect(q.standard!.excludedTop).toBeGreaterThanOrEqual(1);
    expect(q.standard!.efficiency!).toBeGreaterThan(0.85);
  });

  it("melt curve shows one product peak; primer dimers melt lower", () => {
    const q = run({ templateAmount: 1e4 }, { chemistry: "sybr" });
    expect(q.melt!.peaks.length).toBe(1);
    const dimers = run(
      {
        forward: "ACGTACGTAAACCCGGGTTT",
        reverse: "TTTAAACCCGGGTTTACGTA",
        templateAmount: 0,
      },
      { chemistry: "sybr" },
    );
    expect(dimers.melt!.peaks[0]!.t).toBeLessThan(q.melt!.peaks[0]!.t - 5);
    expect(dimers.ntcCq).not.toBeNull();
  });
});

describe("hydrolysis probe chemistry", () => {
  it("detects the target with a probe ~8 °C above the primers", () => {
    const q = run({}, { chemistry: "probe", probe: PROBE, probeUm: 0.25 });
    expect(q.probe!.sites.length).toBe(1);
    expect(q.probe!.tmAbovePrimers).toBeGreaterThan(5);
    expect(q.cq).not.toBeNull();
    expect(q.signal.at(-1)!).toBeLessThanOrEqual(1);
  });

  it("gives no signal with an enzyme lacking 5'→3' exonuclease", () => {
    const q = run(
      { polymeraseId: "hifi", units: 0.4 },
      { chemistry: "probe", probe: PROBE },
    );
    expect(q.cq).toBeNull();
    expect(q.probe!.warnings.some((w) => /exonuclease/.test(w.text))).toBe(
      true,
    );
  });

  it("ignores primer dimers, unlike SYBR", () => {
    const dimerPrimers = {
      forward: "ACGTACGTAAACCCGGGTTT",
      reverse: "TTTAAACCCGGGTTTACGTA",
      templateAmount: 0,
    };
    expect(run(dimerPrimers, { chemistry: "sybr" }).cq).not.toBeNull();
    expect(
      run(dimerPrimers, { chemistry: "probe", probe: PROBE }).cq,
    ).toBeNull();
  });

  it("a mismatched probe binds less at a temperature near its Tm", () => {
    const mm =
      PROBE.slice(0, 12) + (PROBE[12] === "A" ? "C" : "A") + PROBE.slice(13);
    const hot = {
      protocol: { ...QPCR_PRESET.protocol, annealC: 66, extendC: 66 },
    };
    const exact = run(hot, { chemistry: "probe", probe: PROBE }).signal.at(-1)!;
    const mismatched = run(hot, { chemistry: "probe", probe: mm }).signal.at(
      -1,
    )!;
    expect(mismatched).toBeLessThan(exact * 0.8);
  });

  it("flags a probe that is not in the amplicon", () => {
    const q = run(
      {},
      { chemistry: "probe", probe: "ACGTTGCAACGTTGCAACGTTGCA" },
    );
    expect(
      q.probe!.warnings.some((w) => /does not bind the target/.test(w.text)),
    ).toBe(true);
  });
});

describe("probe suggestion", () => {
  it("suggests a probe inside the amplicon that the model then detects", async () => {
    const { suggestProbe } = await import("../../utils/pcr/qpcr");
    const sim = runAll({ input, replicates: 0 }).main;
    const t = sim.products.find((p) => p.kind === "target")!;
    const sug = suggestProbe(
      t.sequence!,
      [ex.forward.length, ex.reverse.length],
      sim.primers!.map((p) => p.tm),
      sim.salt!,
    )!;
    expect(sug).not.toBeNull();
    expect(sug.seq[0]).not.toBe("G");
    expect(sug.tm - Math.max(...sim.primers!.map((p) => p.tm))).toBeGreaterThan(
      5,
    );
    const q = run({}, { chemistry: "probe", probe: sug.seq });
    expect(q.probe!.sites.length).toBe(1);
    expect(q.cq).not.toBeNull();
  });
});

describe("standard curve robustness", () => {
  it("does not fit wells below ~3 expected copies", () => {
    const q = run(
      { templateAmount: 1e4, protocol: { ...input.protocol, cycles: 50 } },
      { chemistry: "sybr", dilution: { factor: 10, points: 8 } },
    );
    const sc = q.standard!;
    expect(sc.belowLod).toBeGreaterThanOrEqual(3);
    expect(sc.used).toBeLessThanOrEqual(5);
  });

  it("trims a compressed top step caused by inhibitor", () => {
    const q = run(
      { inhibitorActivity: 0.5, templateAmount: 1e6 },
      { chemistry: "sybr", dilution: { factor: 10, points: 6 } },
    );
    const sc = q.standard!;
    expect(sc.excludedTop).toBeGreaterThanOrEqual(1);
    expect(sc.topCause).toBe("inhibitor");
    expect(sc.efficiency!).toBeLessThan(1.1);
  });
});

describe("standard-curve notes", () => {
  it("attributes a low point near the NTC to primer dimers", async () => {
    const { standardCurveWarnings } = await import("../../utils/pcr/qpcr");
    const pt = (copies: number, cq: number | null) => ({
      copies,
      dilution: 1e6 / copies,
      cq,
      inhibitorActivity: 1,
    });
    const sc = {
      points: [
        pt(1e6, 20),
        pt(1e5, 23.4),
        pt(1e4, 26.8),
        pt(1e3, 30.2),
        pt(100, 32.5),
      ],
      excludedTop: 0,
      excludedBottom: 1,
      topCause: null,
      undetectedTop: 0,
      belowLod: 0,
      slope: -3.4,
      intercept: 40.4,
      r2: 1,
      efficiency: 0.97,
      used: 4,
    };
    const w = standardCurveWarnings(sc, 33.1);
    expect(w[0]!.text).toMatch(/primer dimers set it/);
    expect(standardCurveWarnings(sc, null)[0]!.text).toMatch(
      /near the threshold/,
    );
  });

  it("does not claim a fit when no efficiency can be derived, and flags inhibited fits", async () => {
    const { standardCurveWarnings } = await import("../../utils/pcr/qpcr");
    const flat = {
      points: [1e6, 1e5, 1e4, 1e3].map((c) => ({
        copies: c,
        dilution: 1,
        cq: 14.8,
        inhibitorActivity: 1,
      })),
      excludedTop: 1,
      excludedBottom: 0,
      topCause: "nonlinear" as const,
      undetectedTop: 0,
      belowLod: 0,
      slope: -0.1,
      intercept: 15,
      r2: 0.2,
      efficiency: null,
      used: 3,
    };
    const w = standardCurveWarnings(flat, 15);
    expect(w.some((x) => /fitted on the remaining/.test(x.text))).toBe(false);
    expect(w.some((x) => x.level === "error")).toBe(true);
    const q = run(
      { inhibitorActivity: 0.2, templateAmount: 1e6 },
      { chemistry: "sybr", dilution: { factor: 10, points: 6 } },
    );
    const notes = standardCurveWarnings(q.standard!, q.ntcCq);
    expect(notes.some((x) => /efficiency \d+ %/.test(x.text))).toBe(true);
  });
});

describe("standard curve with no detected well", () => {
  it("says so as an error instead of blaming the top wells", async () => {
    const { standardCurveWarnings } = await import("../../utils/pcr/qpcr");
    const sc = {
      points: [1e4, 1e3, 1e2].map((c) => ({
        copies: c,
        dilution: 1,
        cq: null,
        inhibitorActivity: 1,
      })),
      excludedTop: 3,
      excludedBottom: 0,
      topCause: "nonlinear" as const,
      undetectedTop: 3,
      belowLod: 0,
      slope: null,
      intercept: null,
      r2: null,
      efficiency: null,
      used: 0,
    };
    const w = standardCurveWarnings(sc, null);
    expect(w).toHaveLength(1);
    expect(w[0]!.level).toBe("error");
  });
});
