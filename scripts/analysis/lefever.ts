// Lefever et al. 2013 Clin Chem 59:1470 (Fig. 1): 9 forward primers tiled
// one base apart, each with 4 possible 3'-terminal bases, against a 64-nt
// template with each of 4 bases at positions 19–23 (0-based), and one
// reverse primer. dCq = Cq(mismatch) − Cq(perfect match, same primer tile).
import { simulate, QPCR_PRESET } from "../../utils/pcr/simulate";

export const TEMPLATE =
  "AGTGATTCGTTTGTCGTGATGAGTTTGGTGTACCCGCTTAGATCCAGGACACTTTCATACGGTT";
// Fig. 1 draws the reverse primer 3'→5' under the template
// (GTCCTGTGAAAGTATGCCAA); 5'→3' it is the reversal, the reverse complement of
// the template's last 20 bases.
export const REVERSE = "AACCGTATGAAAGTGTCCTG";
/** Primer stems (without the variable 3' base), from Fig. 1, top to bottom */
export const STEMS = [
  "GTTTGTCGTGATGAGTTTG",
  "CGTTTGTCGTGATGAGTTT",
  "TCGTTTGTCGTGATGAGTT",
  "TTCGTTTGTCGTGATGAGT",
  "ATTCGTTTGTCGTGATGAG",
  "GATTCGTTTGTCGTGATGA",
  "TGATTCGTTTGTCGTGATG",
  "GTGATTCGTTTGTCGTGAT",
  "AGTGATTCGTTTGTCGTGA",
];
const BASES = ["A", "C", "G", "T"];
export const VAR_POS = [19, 20, 21, 22, 23];

export interface Combo {
  stem: number;
  end: string;
  varPos: number | null;
  varBase: string | null;
  /** distances from the primer 3' end of every mismatch */
  mismatchFrom3: number[];
  cq: number | null;
}

export function runLefever(opts: { mgMm?: number; primerUm?: number; annealC?: number } = {}) {
  const out: Combo[] = [];
  STEMS.forEach((stem, si) => {
    const start = TEMPLATE.indexOf(stem);
    if (start < 0) throw new Error(`stem ${si} not in template`);
    const endPos = start + stem.length; // template index of the primer's 3' base
    const templates: { varPos: number | null; varBase: string | null; seq: string }[] = [
      { varPos: null, varBase: null, seq: TEMPLATE },
    ];
    for (const p of VAR_POS)
      for (const b of BASES)
        if (b !== TEMPLATE[p]) templates.push({ varPos: p, varBase: b, seq: TEMPLATE.slice(0, p) + b + TEMPLATE.slice(p + 1) });
    for (const end of BASES) {
      const fwd = stem + end;
      for (const t of templates) {
        const mm: number[] = [];
        for (let i = 0; i < fwd.length; i++)
          if (start + i < t.seq.length && fwd[i] !== t.seq[start + i]) mm.push(fwd.length - 1 - i);
        const r = simulate({
          template: t.seq,
          forward: fwd,
          reverse: REVERSE,
          circular: false,
          templateAmount: 1e4,
          templateUnit: "copies",
          protocol: { ...QPCR_PRESET.protocol, cycles: 50, annealC: opts.annealC ?? 60, extendC: opts.annealC ?? 60 },
          volumeUl: QPCR_PRESET.volumeUl,
          primerUm: opts.primerUm ?? 0.3,
          dntpUm: 200,
          mgMm: opts.mgMm ?? 3.5,
          monovalentMm: 50,
          polymeraseId: "taq",
          units: 0.5,
          hotStart: true,
          fast: true,
        } as never);
        out.push({ stem: si, end, varPos: t.varPos, varBase: t.varBase, mismatchFrom3: mm.sort((a, b) => a - b), cq: r.kinetics?.ct ?? null });
      }
    }
  });
  return out;
}

const median = (xs: number[]) => {
  const s = [...xs].sort((a, b) => a - b);
  return s.length ? (s[(s.length - 1) >> 1]! + s[s.length >> 1]!) / 2 : NaN;
};

/** Medians of dCq by class, the numbers MISMATCH_BENCHMARK quotes */
export function lefeverSummary(res = runLefever()) {
  const pm = new Map<number, number>();
  res
    .filter((c) => c.mismatchFrom3.length === 0)
    .forEach((c) => pm.set(c.stem, c.cq ?? NaN));
  const dcq = (c: Combo) => (c.cq ?? 50) - pm.get(c.stem)!;
  const single = [0, 1, 2, 3, 4, 5, 6].map((d) => {
    const xs = res
      .filter((c) => c.mismatchFrom3.length === 1 && c.mismatchFrom3[0] === d)
      .map(dcq);
    return { distance: d, n: xs.length, median: median(xs), min: Math.min(...xs), max: Math.max(...xs) };
  });
  const dbl = res
    .filter((c) => c.mismatchFrom3.length === 2 && c.mismatchFrom3[0] === 0 && c.mismatchFrom3[1]! <= 4)
    .map(dcq);
  return {
    combos: res.length,
    single,
    terminalPlusOne: {
      n: dbl.length,
      median: median(dbl),
      mean: dbl.reduce((a, b) => a + b, 0) / dbl.length,
      min: Math.min(...dbl),
      max: Math.max(...dbl),
    },
  };
}

// ---- Checks not used for fitting ------------------------------------------------
// (1) Blocking: Lefever et al. report that 4 mismatches in one primer
// (except 4 adjacent ones near the 5' end) and >= 5 over both primers block
// amplification almost completely. Mismatches are placed in the 3'-terminal
// 16 bases of the original forward primer (*), spread out (every 3rd base
// from the 3' end), or split over both primers.
// (2) Concentration independence of single-mismatch dCq, 20 to 2e7 copies.
const BASE_FWD = STEMS[4]! + TEMPLATE[STEMS[4]!.length + TEMPLATE.indexOf(STEMS[4]!)]!;
const swap = (b: string) => ({ A: "C", C: "A", G: "T", T: "G" })[b as "A"]!;
function withMismatches(seq: string, fromEnd: number[]) {
  const a = seq.split("");
  for (const d of fromEnd) a[a.length - 1 - d] = swap(a[a.length - 1 - d]!);
  return a.join("");
}
function cqOf(fwd: string, rev: string, copies = 1e4, maxMismatches?: number): number | null {
  const r = simulate({
    template: TEMPLATE,
    forward: fwd,
    reverse: rev,
    circular: false,
    templateAmount: copies,
    templateUnit: "copies",
    protocol: { ...QPCR_PRESET.protocol, cycles: 50, annealC: 60, extendC: 60 },
    volumeUl: QPCR_PRESET.volumeUl,
    primerUm: 0.3,
    dntpUm: 200,
    mgMm: 3.5,
    monovalentMm: 50,
    polymeraseId: "taq",
    units: 0.5,
    hotStart: true,
    fast: true,
    maxMismatches,
  } as never);
  return r.kinetics?.ct ?? null;
}
/**
 * The site search is widened to 8 mismatches (default 3) so that "blocked"
 * means the kinetics never reach the threshold, not that the search found no
 * site.
 */
export function blockingChecks(maxMismatches = 8) {
  const pm = cqOf(BASE_FWD, REVERSE)!;
  const d = (c: number | null) => (c == null ? null : c - pm);
  const cases = [
    { label: "1 mismatch, 3' terminal", fwd: [0], rev: [] as number[] },
    { label: "2 mismatches (0, 3)", fwd: [0, 3], rev: [] },
    { label: "3 mismatches (0, 3, 6)", fwd: [0, 3, 6], rev: [] },
    { label: "4 mismatches (0, 3, 6, 9)", fwd: [0, 3, 6, 9], rev: [] },
    { label: "4 mismatches internal (3, 6, 9, 12)", fwd: [3, 6, 9, 12], rev: [] },
    { label: "4 adjacent near 5' end (12–15)", fwd: [12, 13, 14, 15], rev: [] },
    { label: "3 + 2 over both primers", fwd: [0, 3, 6], rev: [0, 3] },
    { label: "2 + 2 over both primers", fwd: [0, 3], rev: [0, 3] },
  ];
  return {
    perfectCq: pm,
    cases: cases.map((c) => ({
      ...c,
      dCq: d(cqOf(withMismatches(BASE_FWD, c.fwd), withMismatches(REVERSE, c.rev), 1e4, maxMismatches)),
    })),
  };
}
export function concentrationChecks() {
  const levels = [20, 200, 2e3, 2e4, 2e5, 2e6, 2e7];
  const one = withMismatches(BASE_FWD, [0]);
  const two = withMismatches(BASE_FWD, [0, 3]);
  return levels.map((n) => {
    const pm = cqOf(BASE_FWD, REVERSE, n)!;
    const a = cqOf(one, REVERSE, n);
    const b = cqOf(two, REVERSE, n);
    return { copies: n, single: a == null ? null : a - pm, double: b == null ? null : b - pm };
  });
}

if (process.env.LEFEVER_CHECKS) {
  console.log(JSON.stringify(lefeverSummary(), null, 1));
  console.log(JSON.stringify(blockingChecks(), null, 1));
  console.log(JSON.stringify(concentrationChecks(), null, 1));
}
