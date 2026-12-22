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
    terminalPlusOne: { n: dbl.length, median: median(dbl), min: Math.min(...dbl), max: Math.max(...dbl) },
  };
}
