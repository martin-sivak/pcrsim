import { describe, expect, it } from "vitest";
import { BENCHMARKS, DIMER_END_RULE } from "../../utils/pcr/benchmarks";
import { computeBenchmarks, computeEndRuleCheck } from "./benchStats";

// The site shows BENCHMARKS; this test recomputes every number from the
// fixtures so published accuracy claims can never drift from the model.
describe("published benchmark numbers", () => {
  const live = computeBenchmarks() as unknown as Record<
    string,
    Record<string, number>
  >;
  for (const row of BENCHMARKS) {
    it(`${row.label} vs ${row.reference}`, () => {
      const s = live[row.id]!;
      expect(s.n).toBe(row.n);
      for (const k of ["mae", "median", "p90", "max", "bias"] as const) {
        expect(Math.abs(s[k]! - row[k]), `${row.id}.${k}`).toBeLessThan(0.006);
      }
    });
  }
  it("hairpin detection agreement", async () => {
    const { HAIRPIN_DETECTION: H } = await import("../../utils/pcr/benchmarks");
    const ref = (await import("../fixtures/structure-reference.json")).default;
    const { foldHairpin } = await import("../../utils/pcr/thermo/fold");
    const { P3 } = await import("./benchStats");
    const c = {
      both: 0,
      refOnly: 0,
      refOnlyPos: 0,
      ours: 0,
      oursMax: -Infinity,
      none: 0,
    };
    for (const r of ref.hairpin) {
      const o = foldHairpin(r.seq, P3);
      if (r.dG != null && o) c.both++;
      else if (r.dG != null) {
        c.refOnly++;
        if (r.dG > 0) c.refOnlyPos++;
      } else if (o) {
        c.ours++;
        c.oursMax = Math.max(c.oursMax, o.dG);
      } else c.none++;
    }
    expect(ref.hairpin).toHaveLength(H.primers);
    expect(c.both).toBe(H.both);
    expect(c.refOnly).toBe(H.primer3OnlyPositiveDG);
    expect(c.refOnlyPos).toBe(H.primer3OnlyPositiveDG);
    expect(c.ours).toBe(H.oursOnly);
    expect(c.oursMax).toBeLessThanOrEqual(H.oursOnlyMaxDG + 0.01);
    expect(c.none).toBe(H.neither);
    // classify the shared hairpins by their ΔG difference
    const { saltEntropy, sodiumEquivalent } = await import(
      "../../utils/pcr/thermo/nn"
    );
    const step = -(310.15 * saltEntropy(1, sodiumEquivalent(P3))) / 1000;
    const k = { exact: 0, quirk: 0, other: 0 };
    for (const r of ref.hairpin) {
      const o = foldHairpin(r.seq, P3);
      if (r.dG == null || !o) continue;
      const d = o.dG - r.dG;
      if (Math.abs(d) < 0.01) k.exact++;
      else if (Math.abs(d - step) < 0.01 && o.threePrime) k.quirk++;
      else k.other++;
    }
    expect(k).toEqual({
      exact: H.exact,
      quirk: H.saltStepQuirk,
      other: H.other,
    });
  });

  it("dimer bias vs Primer3 is the duplex-end rule", async () => {
    const check = computeEndRuleCheck();
    const { foldDimer } = await import("../../utils/pcr/thermo/fold");
    const { P3 } = await import("./benchStats");
    const sref = (await import("../fixtures/structure-reference.json")).default;
    const sym = sref.homodimer.filter((r) => {
      const f = foldDimer(r.seq, r.seq, P3, 37, false, "primer3");
      return f && r.dG != null && Math.abs(f.dG - r.dG - 0.434) < 0.01;
    }).length;
    expect(sym).toBe(DIMER_END_RULE.homodimerSymmetryOnly);
    for (const id of ["homodimerDG", "heterodimerDG"] as const) {
      const s = check[id];
      const row = DIMER_END_RULE[id];
      expect(s.n).toBe(row.n);
      for (const k of ["mae", "median", "p90", "max", "bias"] as const)
        expect(Math.abs(s[k] - row[k]), `${id}.${k}`).toBeLessThan(0.006);
    }
  });
});

describe("published validation numbers", async () => {
  const { DILUTION_BENCHMARK, LOW_COPY_BENCHMARK, MELT_BENCHMARK } =
    await import("../../utils/pcr/benchmarks");
  const { dilutionBenchmark, lowCopyBenchmark } = await import("./qpcrBench");
  const { midpointTm } = await import("../../utils/pcr/melt");
  const { gcFraction } = await import("../../utils/pcr/sequence");

  it("low-copy noise vs Ruijter et al. 2013", () => {
    const live = lowCopyBenchmark();
    LOW_COPY_BENCHMARK.forEach((row, i) => {
      expect(live[i]!.copies).toBe(row.copies);
      expect(live[i]!.replicates).toBe(row.replicates);
      expect(Math.abs(live[i]!.observedSd - row.observedSd)).toBeLessThan(
        0.002,
      );
      expect(Math.abs(live[i]!.predictedSd - row.predictedSd)).toBeLessThan(
        0.002,
      );
      for (const key of [
        "observedSdLo",
        "observedSdHi",
        "poissonSd",
        "withTechnicalSd",
      ] as const)
        expect(Math.abs(live[i]![key] - row[key])).toBeLessThan(0.002);
    });
  });

  for (const row of DILUTION_BENCHMARK)
    it(`dilution prediction: ${row.dataset}`, () => {
      const live = dilutionBenchmark(row.dataset as never);
      expect(live.dilutions).toBe(row.dilutions);
      expect(Math.abs(live.modelMae - row.modelMae)).toBeLessThan(0.002);
      expect(Math.abs(live.idealMae - row.idealMae)).toBeLessThan(0.002);
      expect(live.modelMissed).toBe(row.modelMissed);
      expect(Math.abs(live.e100Mae - row.e100Mae)).toBeLessThan(0.002);
      expect(Math.abs(live.e90Mae - row.e90Mae)).toBeLessThan(0.002);
      expect(Math.abs(live.looMae - row.looMae)).toBeLessThan(0.002);
      expect(Math.abs(live.shapeRmsePct - row.shapeRmsePct)).toBeLessThan(0.06);
      expect(Math.abs(live.mak2Mae - row.mak2Mae)).toBeLessThan(0.002);
      expect(live.mak2Missed).toBe(row.mak2Missed);
    }, 120000);

  it("long-DNA melting vs Marmur & Doty", () => {
    const rnd = (n: number, seed: number, gc: number) => {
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
    };
    const ssc = { monovalentMm: 195, mgMm: 0, dntpMm: 0, oligoNm: 300 };
    const d = [0.3, 0.4, 0.5, 0.6, 0.7].map((gc) => {
      const s = rnd(2000, 21, gc);
      return Math.abs(midpointTm(s, ssc) - (69.3 + 0.41 * gcFraction(s) * 100));
    });
    expect(d.length).toBe(MELT_BENCHMARK.n);
    expect(
      Math.abs(d.reduce((a, b) => a + b, 0) / d.length - MELT_BENCHMARK.mae),
    ).toBeLessThan(0.006);
    expect(Math.abs(Math.max(...d) - MELT_BENCHMARK.max)).toBeLessThan(0.006);
  });
});

describe("primer Tm vs measured melting temperatures", async () => {
  const { MEASURED_TM_BENCHMARK } = await import("../../utils/pcr/benchmarks");
  const ref = (await import("../fixtures/tm-measured.json")).default;
  const { nnParams, tmFromParams } = await import("../../utils/pcr/thermo/nn");
  const { stats } = await import("./benchStats");
  const predict = (
    r: (typeof ref.rows)[number],
    method: "owczarzy2008" | "santalucia1998",
  ) =>
    tmFromParams(nnParams(r.seq), {
      monovalentMm: r.naM * 1000,
      mgMm: 0,
      dntpMm: 0,
      oligoNm: r.ctM * 1e9,
      method,
    });

  it("fixture size", () => {
    expect(ref.rows).toHaveLength(MEASURED_TM_BENCHMARK.n);
    expect(new Set(ref.rows.map((r) => r.seq)).size).toBe(
      MEASURED_TM_BENCHMARK.sequences,
    );
    expect(ref.excluded).toHaveLength(MEASURED_TM_BENCHMARK.excluded);
  });

  for (const row of MEASURED_TM_BENCHMARK.rows)
    it(row.method, () => {
      const s = stats(
        ref.rows.map((r) => [r.tm, predict(r, row.id as "owczarzy2008")]),
      );
      expect(s.n).toBe(MEASURED_TM_BENCHMARK.n); // every prediction finite
      for (const k of ["mae", "median", "p90", "max", "bias"] as const)
        expect(Math.abs(s[k] - row[k]), k).toBeLessThan(0.006);
    });

  it("ranges, design, per-salt bias and the concentration check", () => {
    const B = MEASURED_TM_BENCHMARK;
    const lens = ref.rows.map((r) => r.seq.length);
    const nas = ref.rows.map((r) => r.naM);
    expect([Math.min(...lens), Math.max(...lens)]).toEqual(B.lengthRange);
    expect([Math.min(...nas), Math.max(...nas)]).toEqual(B.naRange);
    const design = B.biasBySalt.map((x) => x.naM);
    const bySeq = new Map<string, Set<number>>();
    for (const r of ref.rows)
      if (design.includes(r.naM))
        bySeq.set(r.seq, (bySeq.get(r.seq) ?? new Set()).add(r.naM));
    const full = [...bySeq.values()].filter((x) => x.size === 5).length;
    expect(full).toBe(B.owczarzyDesign.sequences);
    expect(full * 5).toBe(B.owczarzyDesign.measurements);
    for (const row of B.biasBySalt)
      for (const m of ["owczarzy2008", "santalucia1998"] as const) {
        const rs = ref.rows.filter((r) => r.naM === row.naM);
        const b = rs.reduce((t, r) => t + predict(r, m) - r.tm, 0) / rs.length;
        expect(Math.abs(b - row[m]), `${m} at ${row.naM}`).toBeLessThan(0.006);
      }
    const halved =
      ref.rows.reduce(
        (t, r) =>
          t +
          tmFromParams(nnParams(r.seq), {
            monovalentMm: r.naM * 1000,
            mgMm: 0,
            dntpMm: 0,
            oligoNm: r.ctM * 1e9 * 0.5,
            method: "owczarzy2008",
          }) -
          r.tm,
        0,
      ) / ref.rows.length;
    expect(Math.abs(halved - B.halvedConcentrationBias)).toBeLessThan(0.006);
    // fit (design) vs held-out rows
    const inDesign = (r: (typeof ref.rows)[number]) =>
      bySeq.get(r.seq)?.size === 5 && design.includes(r.naM);
    for (const [key, rows] of [
      ["design", ref.rows.filter(inDesign)],
      ["independent", ref.rows.filter((r) => !inDesign(r))],
    ] as const) {
      const pub = B.split[key];
      expect(rows).toHaveLength(pub.n);
      for (const m of ["owczarzy2008", "santalucia1998"] as const) {
        const d = rows.map((r) => predict(r, m) - r.tm);
        const mae = d.reduce((t, x) => t + Math.abs(x), 0) / d.length;
        const bias = d.reduce((t, x) => t + x, 0) / d.length;
        expect(Math.abs(mae - pub[m].mae), `${key} ${m} mae`).toBeLessThan(
          0.006,
        );
        expect(Math.abs(bias - pub[m].bias), `${key} ${m} bias`).toBeLessThan(
          0.006,
        );
      }
    }
  });

  it("cluster bootstrap over sequences", async () => {
    const { measuredTmBootstrap } = await import("./benchStats");
    const b = measuredTmBootstrap(ref.rows, {
      owczarzy2008: (i) => predict(ref.rows[i]!, "owczarzy2008"),
      santalucia1998: (i) => predict(ref.rows[i]!, "santalucia1998"),
    });
    const pub = MEASURED_TM_BENCHMARK.bootstrap;
    expect(b.sequences).toBe(MEASURED_TM_BENCHMARK.sequences);
    for (const m of ["owczarzy2008", "santalucia1998"] as const) {
      expect(
        Math.abs(b.methods[m]!.perSequenceMae - pub[m].perSequenceMae),
      ).toBeLessThan(0.006);
      b.methods[m]!.ci.forEach((v, k) =>
        expect(Math.abs(v - pub[m].ci[k]!)).toBeLessThan(0.006),
      );
    }
    b.difference.forEach((v, k) =>
      expect(Math.abs(v - pub.difference[k]!)).toBeLessThan(0.006),
    );
  });

  it("bias near 1 M Na+ comes from the nearest-neighbour parameters", () => {
    const at1M = ref.rows.filter((r) => r.naM === 1.02);
    for (const m of ["owczarzy2008", "santalucia1998"] as const) {
      const bias =
        at1M.reduce((s, r) => s + predict(r, m) - r.tm, 0) / at1M.length;
      expect(Math.abs(bias - MEASURED_TM_BENCHMARK.biasAt1M[m])).toBeLessThan(
        0.006,
      );
    }
  });
});

describe("whole-genome melting snapshot", async () => {
  const { GENOME_TM_BENCHMARK, GENOME_TM_ROWS } = await import(
    "../../utils/pcr/benchmarks"
  );
  const data = (await import("../fixtures/genome-tm.json")).default;
  const { genomeStats } = await import("./genomeBench");

  it("Schildkraut residual summary", async () => {
    const { GENOME_TM_NOTES: N } = await import("../../utils/pcr/benchmarks");
    expect(N.schildkrautN).toBe(10);
    expect(N.schildkrautBias).toBeCloseTo(2.94, 1);
    expect(N.schildkrautSd).toBeCloseTo(1.17, 1);
    expect(Math.abs(N.schildkrautSlope)).toBeLessThan(
      N.schildkrautT * N.schildkrautSlopeSe,
    );
    expect(N.schildkrautT).toBeCloseTo(2.306, 3);
    expect(N.schildkrautSlopeNoTop.slope).toBeCloseTo(-1.74, 1);
    expect(N.schildkrautSlopeNoTop.se).toBeCloseTo(0.63, 1);
    expect(N.schildkrautSlopeNoTop.bound).toBeCloseTo(3.23, 1);
    expect(N.labGapMatchedSalt).toBeCloseTo(4.6, 1);
  });

  it("quoted salt ranges follow from the rows", () => {
    const range = (rows: typeof GENOME_TM_ROWS) => {
      const na = rows.map((r) => r.naM);
      return `${Math.min(...na)}–${Math.max(...na)} M Na⁺`;
    };
    const ecoli = GENOME_TM_ROWS.filter((r) =>
      r.organism.startsWith("Escherichia"),
    );
    const other = GENOME_TM_ROWS.filter(
      (r) => !r.organism.startsWith("Escherichia"),
    );
    expect(range(other)).toBe(GENOME_TM_BENCHMARK.genomes.naRange);
    const gc = other.map((r) => Math.round(r.gc * 100));
    expect(`${Math.min(...gc)}–${Math.max(...gc)} % GC`).toBe(
      GENOME_TM_BENCHMARK.genomes.gcRange,
    );
    expect(range(ecoli)).toBe(GENOME_TM_BENCHMARK.ecoli.naRange);
  });

  it("rows match the fixture measurements", () => {
    expect(GENOME_TM_ROWS).toHaveLength(data.rows.length);
    GENOME_TM_ROWS.forEach((r, i) => {
      expect(r.organism).toBe(data.rows[i]!.organism);
      expect(r.naM).toBe(data.rows[i]!.naM);
      expect(r.measured).toBe(data.rows[i]!.tm);
    });
  });

  it("published aggregates follow from the rows", () => {
    const s = genomeStats(GENOME_TM_ROWS.map((r) => ({ ...r, gc: 0 })));
    for (const key of ["genomes", "ecoli"] as const) {
      expect(s[key].n).toBe(GENOME_TM_BENCHMARK[key].n);
      for (const k of ["mae", "median", "max", "bias"] as const)
        expect(
          Math.abs(s[key][k] - GENOME_TM_BENCHMARK[key][k]),
          `${key}.${k}`,
        ).toBeLessThan(0.006);
    }
  });
});

describe("genome melting code path at build time", () => {
  // The genome table is recomputed only with the opt-in genome test (it needs
  // ~75 MB of sequences). This snapshot runs the same streaming solver on
  // fixed synthetic 100 kb "genomes" at the benchmark's salts, so any change
  // to the long-DNA model fails the normal build too.
  const gcSeq = (n: number, gc: number, seed: number) => {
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
  };
  const SNAPSHOT: [number, number, number][] = [
    [0.3, 0.016, 64.675],
    [0.3, 0.0732, 75.388],
    [0.3, 0.15, 80.437],
    [0.5, 0.016, 73.928],
    [0.5, 0.0732, 83.796],
    [0.5, 0.15, 88.44],
    [0.7, 0.016, 84.065],
    [0.7, 0.0732, 92.893],
    [0.7, 0.15, 97.058],
  ];
  it("multi-chromosome input and N runs are handled", async () => {
    const { encodeStacks, genomeMidpointTm } = await import(
      "../../utils/pcr/melt"
    );
    const salt = { monovalentMm: 73.2, mgMm: 0, dntpMm: 0, oligoNm: 1 };
    const a = gcSeq(60000, 0.5, 11);
    const b = gcSeq(40000, 0.5, 12);
    const one = genomeMidpointTm([encodeStacks(a + b)], salt);
    const two = genomeMidpointTm([encodeStacks(a), encodeStacks(b)], salt);
    const withN = genomeMidpointTm(
      [encodeStacks(a + "N".repeat(500) + b)],
      salt,
    );
    expect(Math.abs(two - one)).toBeLessThan(0.05);
    expect(Math.abs(withN - one)).toBeLessThan(0.05);
  });

  it("synthetic genome midpoints match the snapshot", async () => {
    const { encodeStacks, genomeMidpointTm } = await import(
      "../../utils/pcr/melt"
    );
    for (const [gc, na, tm] of SNAPSHOT) {
      const live = genomeMidpointTm([encodeStacks(gcSeq(100000, gc, 11))], {
        monovalentMm: na * 1000,
        mgMm: 0,
        dntpMm: 0,
        oligoNm: 1,
      });
      expect(Math.abs(live - tm), `${gc} GC, ${na} M`).toBeLessThan(0.01);
    }
  });
});

// Opt-in (BENCH_CALIBRATION=1, a few minutes): the competition-scale grid
// and leave-one-dataset-out folds behind COMPETITION_CALIBRATION.
describe.runIf(process.env.BENCH_CALIBRATION)(
  "competition-scale calibration",
  async () => {
    const { COMPETITION_CALIBRATION: C } = await import(
      "../../utils/pcr/benchmarks"
    );
    const { COMPETITION_SCALE } = await import("../../utils/pcr/kinetics");
    const { dilutionBenchmark, DILUTION_DATASETS } = await import(
      "./qpcrBench"
    );
    it("grid, folds and the model's value agree", () => {
      const mae = C.grid.map((k) =>
        DILUTION_DATASETS.map((d) => dilutionBenchmark(d, k).modelMae),
      );
      C.grid.forEach((_, g) => {
        const m = mae[g]!.reduce((a, b) => a + b, 0) / mae[g]!.length;
        expect(Math.abs(m - C.meanByScale[g]!)).toBeLessThan(0.002);
      });
      C.folds.forEach((f, h) => {
        let best = 0;
        let bestV = Infinity;
        C.grid.forEach((_, g) => {
          const v =
            mae[g]!.filter((_, d) => d !== h).reduce((a, b) => a + b, 0) / 3;
          if (v < bestV) [best, bestV] = [g, v];
        });
        expect(DILUTION_DATASETS[h]).toBe(f.heldOut);
        expect(C.grid[best]).toBe(f.chosen);
        expect(Math.abs(mae[best]![h]! - f.heldOutMae)).toBeLessThan(0.002);
      });
      expect(C.folds.every((f) => f.chosen === COMPETITION_SCALE)).toBe(true);
    }, 1200000);
  },
);

describe("mismatch benchmark (Lefever et al. 2013 design)", async () => {
  const { MISMATCH_BENCHMARK: M } = await import("../../utils/pcr/benchmarks");
  const L = await import("../../scripts/analysis/lefever");
  const fit = (await import("../../data/mismatch-fit.json")).default;
  const { MISMATCH_PENALTY } = await import("../../utils/pcr/binding");
  it("fit parameters and leave-one-position-out error", () => {
    expect(MISMATCH_PENALTY).toEqual(fit.used);
    expect(Math.abs(fit.lopoMae - M.lopoMae)).toBeLessThan(0.005);
  });
  it("model medians and the double-mismatch check", () => {
    const s = L.lefeverSummary();
    expect(s.combos).toBe(M.combos);
    s.single.forEach((r, d) =>
      expect(Math.abs(r.median - M.byDistance[d]!)).toBeLessThan(0.01),
    );
    expect(s.terminalPlusOne.n).toBe(M.checks.double.n);
    expect(Math.abs(s.terminalPlusOne.mean - M.checks.double.modelMean)).toBeLessThan(0.01);
  }, 120000);
  it("blocking and concentration checks", () => {
    const b = L.blockingChecks();
    const byLabel = Object.fromEntries(b.cases.map((c) => [c.label, c.dCq]));
    expect(byLabel["4 mismatches (0, 3, 6, 9)"]).toBeNull();
    expect(byLabel["4 mismatches internal (3, 6, 9, 12)"]).toBeNull();
    expect(byLabel["3 + 2 over both primers"]).toBeNull();
    expect(Math.abs(byLabel["4 adjacent near 5' end (12–15)"]! - M.checks.blocking[2]!.dCq!)).toBeLessThan(0.01);
    const c = L.concentrationChecks();
    const rng = (k: "single" | "double") => [
      Math.min(...c.map((r) => r[k]!)),
      Math.max(...c.map((r) => r[k]!)),
    ];
    for (const k of ["single", "double"] as const)
      rng(k).forEach((v, i) =>
        expect(Math.abs(v - M.checks.concentration[k][i]!)).toBeLessThan(0.01),
      );
  }, 120000);
});
