import { describe, expect, it } from "vitest";
import data from "../fixtures/genome-tm.json";
import {
  GENOME_TM_BENCHMARK,
  GENOME_TM_ROWS,
} from "../../utils/pcr/benchmarks";
import {
  genomesAvailable,
  genomeRow,
  genomeStats,
  type GenomeRow,
} from "./genomeBench";

// Opt-in (~90 s): `npm run test:genomes`, after fetching the sequences
// (~75 MB) with: python3 -I scripts/bench/gen_genome_tm_fixtures.py --fetch
// Each measurement is its own test (a few seconds each) so the test worker
// stays responsive.
describe.skipIf(!process.env.BENCH_GENOMES || !genomesAvailable())(
  "whole-genome melting vs measured Tm",
  () => {
    const rows: GenomeRow[] = [];
    data.rows.forEach((r, i) =>
      it(`${r.organism} at ${r.naM} M Na+`, async () => {
        // yield to the event loop so the worker can answer the test runner
        await new Promise((done) => setTimeout(done, 0));
        rows[i] = genomeRow(r);
        // per-row snapshot: a change anywhere in the melt model shows up here
        expect(
          Math.abs(rows[i]!.predicted - GENOME_TM_ROWS[i]!.predicted),
        ).toBeLessThan(0.01);
        expect(Math.abs(rows[i]!.gc - GENOME_TM_ROWS[i]!.gc)).toBeLessThan(
          1e-4,
        );
      }, 120000),
    );

    it("published numbers", () => {
      const s = genomeStats(rows);
      // the quoted GC range of the non-E. coli genomes
      const gc = rows
        .filter((r) => !r.organism.startsWith("Escherichia"))
        .map((r) => Math.round(r.gc * 100));
      expect(`${Math.min(...gc)}–${Math.max(...gc)} % GC`).toBe(
        GENOME_TM_BENCHMARK.genomes.gcRange,
      );
      for (const [key, live] of [
        ["genomes", s.genomes],
        ["ecoli", s.ecoli],
      ] as const) {
        const pub = GENOME_TM_BENCHMARK[key];
        expect(live.n).toBe(pub.n);
        for (const k of ["mae", "median", "max", "bias"] as const)
          expect(Math.abs(live[k] - pub[k]), `${key}.${k}`).toBeLessThan(0.01);
      }
    });
  },
);
