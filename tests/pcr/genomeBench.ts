// Long-DNA melting benchmark: model absorbance midpoint vs measured Tm of
// whole genomes (tests/fixtures/genome-tm.json). Needs the genome sequences,
// fetched by `python3 -I scripts/bench/gen_genome_tm_fixtures.py --fetch`
// into scripts/bench/.cache/genomes (~75 MB, not committed).
import { createHash } from "node:crypto";
import { existsSync, readFileSync } from "node:fs";
import { resolve } from "node:path";
import data from "../fixtures/genome-tm.json";
import sources from "../../scripts/bench/genome-sources.json";
import { encodeStacks, genomeMidpointTm } from "../../utils/pcr/melt";
import { stats } from "./benchStats";

export const GENOME_CACHE = resolve(
  __dirname,
  "../../scripts/bench/.cache/genomes",
);
export const genomesAvailable = () =>
  data.rows.every((r) =>
    r.accessions.every((a) => existsSync(resolve(GENOME_CACHE, `${a}.fa`))),
  );

const encoded = new Map<string, Uint8Array>();
function load(acc: string): Uint8Array {
  if (!encoded.has(acc)) {
    const fa = readFileSync(resolve(GENOME_CACHE, `${acc}.fa`), "utf8");
    const seq = fa
      .slice(fa.indexOf("\n") + 1)
      .replace(/\s+/g, "")
      .toUpperCase();
    // the cached file must be the exact sequence behind the published rows
    const want = (
      sources as Record<string, { sha256: string; version: string }>
    )[acc];
    const got = createHash("sha256").update(seq).digest("hex");
    if (!want || got !== want.sha256)
      throw new Error(
        `${acc}: cached genome differs from ${want?.version ?? "the recorded version"}; re-fetch it`,
      );
    encoded.set(acc, encodeStacks(seq));
  }
  return encoded.get(acc)!;
}

export interface GenomeRow {
  organism: string;
  naM: number;
  measured: number;
  predicted: number;
  source: string;
  gc: number;
}

export function genomeRow(r: (typeof data.rows)[number]): GenomeRow {
  const chroms = r.accessions.map(load);
  const salt = { monovalentMm: r.naM * 1000, mgMm: 0, dntpMm: 0, oligoNm: 1 };
  // GC fraction from the stack codes (first base of each step)
  let gc = 0;
  let n = 0;
  for (const c of chroms)
    for (let i = 0; i < c.length; i++) {
      const code = c[i]!;
      if (code === 255) continue;
      const first = code >> 2;
      if (first === 1 || first === 2) gc++;
      n++;
    }
  return {
    organism: r.organism,
    naM: r.naM,
    measured: r.tm,
    predicted: genomeMidpointTm(chroms, salt),
    source: r.source,
    gc: gc / n,
  };
}

export const genomeBenchmark = (): GenomeRow[] => data.rows.map(genomeRow);

export function genomeStats(rows: GenomeRow[]) {
  const all = stats(rows.map((r) => [r.measured, r.predicted]));
  const genomes = stats(
    rows
      .filter((r) => !r.organism.startsWith("Escherichia"))
      .map((r) => [r.measured, r.predicted]),
  );
  const ecoli = stats(
    rows
      .filter((r) => r.organism.startsWith("Escherichia"))
      .map((r) => [r.measured, r.predicted]),
  );
  return { all, genomes, ecoli };
}
