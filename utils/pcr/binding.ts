// =============================================================================
// Primer binding-site search and product prediction.
//
// Each primer is compared ungapped against both strands of the template,
// allowing up to `maxMismatches` substitutions. Mismatches near the 3' end
// are weighted: the polymerase extends a primer with a mismatched 3'
// terminus far less efficiently. The per-position factors below are coarse
// summaries of measured effects (Lefever et al. 2013 Clin Chem 59:1470; see
// mismatchExtensionFactor). We do not model mismatch type, only position.
// Sites are anchored at the primer's 3' end, so 5'-tailed primers find
// their template site (see MIN_ANCHOR_NT). Gaps (indels) are not considered. Duplex stability of mismatched sites uses
// the SantaLucia & Hicks (2004) mismatch, terminal-mismatch and dangling-end
// parameters (fold.ts: siteDuplex).
// =============================================================================

import { reverseComplement } from "./sequence";
import { siteDuplex } from "./thermo/fold";
import {
  tmFromParams,
  type DuplexParams,
  type SaltConditions,
} from "./thermo/nn";

/**
 * Extension penalty of one mismatch at distance d from the 3' end (d = 0 is
 * the 3'-terminal base), in cycles: P(d) = A·exp(−d/λ), so the relative
 * extension efficiency is 2^(−P(d)). A and λ are fitted to the single-
 * mismatch delays of Lefever et al. 2013 (Clin Chem 59:1470, Fig. 2B,
 * median of 5 master mixes; tests/fixtures/lefever-fig2b.json), with the
 * thermodynamic penalty of the mismatch computed separately (fold.ts). Leave-
 * one-position-out errors, double mismatches and blocking are checks
 * (benchmarks.ts MISMATCH_BENCHMARK). Mismatch type is not modelled.
 */
export const MISMATCH_PENALTY = { a: 5.08, lambda: 1.35 };
export function mismatchExtensionFactor(d: number): number {
  if (d >= 8) return 1; // "almost negligible for position 8 and higher"
  return 2 ** -(MISMATCH_PENALTY.a * Math.exp(-d / MISMATCH_PENALTY.lambda));
}

export interface BindingSite {
  /** Index of the primer in the primers array */
  primer: number;
  /**
   * "+" : primer sequence matches the top strand (it anneals to the bottom
   *       strand and extends to the right, towards higher coordinates).
   * "-" : primer matches the bottom strand (extends to the left).
   */
  strand: "+" | "-";
  /** Footprint on the top-strand coordinate system, [start, end) */
  start: number;
  end: number;
  /** 5' primer bases left unpaired on the original template (a tail) */
  tail: number;
  /** Mismatches within the paired footprint (the tail is not counted) */
  mismatches: number;
  /** Distances of mismatches from the primer's 3' end */
  mismatchFrom3: number[];
  /** Product of per-mismatch extension factors (1 for a perfect match) */
  extensionFactor: number;
  /** Nearest-neighbour parameters of the primer/site duplex */
  params: DuplexParams | null;
  /** Tm of the primer/site duplex at the reaction conditions, °C */
  tm: number;
}

export interface SearchOptions {
  maxMismatches?: number;
  circular?: boolean;
  /** Ignore sites whose duplex Tm is below this, °C */
  minTm?: number;
  /** Cap per primer and strand, keeping the most stable sites */
  maxSitesPerPrimer?: number;
}

/**
 * Shortest 3' segment that can anchor a primer on the template. A 5' tail
 * (restriction site, adapter, T7 promoter…) does not pair with the original
 * template, so sites are anchored at the primer's 3' end and extended towards
 * the 5' end only while that pays: each extra paired base scores +1, each
 * mismatch −MISMATCH_COST, roughly the free energy of an internal mismatch
 * (+1 to +4 kcal/mol, SantaLucia & Hicks 2004) against a stacked pair
 * (about −1.5). Whatever lies 5' of the best segment is treated as an
 * unpaired tail: it is copied into the product and pairs fully from the
 * second cycle on.
 */
export const MIN_ANCHOR_NT = 12;
const MISMATCH_COST = 3;

/** Find binding sites of every primer on both strands of the template */
export function findBindingSites(
  template: string,
  primers: string[],
  salt: SaltConditions,
  opts: SearchOptions = {},
): BindingSite[] {
  const maxMm = opts.maxMismatches ?? 3;
  const minTm = opts.minTm ?? 30;
  const cap = opts.maxSitesPerPrimer ?? 200;
  const L = template.length;
  const sites: BindingSite[] = [];

  primers.forEach((primer, pi) => {
    const m = primer.length;
    if (m < 8 || m > L) return;
    const minK = Math.min(m, MIN_ANCHOR_NT);
    // circular templates: pad both sides so sites can cross the origin
    const pad = opts.circular ? m - 1 : 0;
    const hay = opts.circular
      ? template.slice(L - pad) + template + template.slice(0, pad)
      : template;
    const rc = reverseComplement(primer);
    const found: BindingSite[] = [];

    for (const strand of ["+", "-"] as const) {
      for (let a = pad; a < pad + L; a++) {
        // a = template position paired with the primer's 3'-terminal base;
        // walk towards the primer's 5' end
        let mm = 0;
        let paired = 0;
        let bestK = 0;
        let bestScore = -Infinity;
        let bestMm = 0;
        for (let j = 0; j < m; j++) {
          const h = strand === "+" ? hay[a - j] : hay[a + j];
          if (h === undefined) break;
          const q = strand === "+" ? primer[m - 1 - j] : rc[j];
          if (q !== h || h === "N") {
            if (++mm > maxMm) break;
          } else paired++;
          const k = j + 1;
          const score = paired - MISMATCH_COST * mm;
          if (k >= minK && score >= bestScore) {
            bestScore = score;
            bestK = k;
            bestMm = mm;
          }
        }
        if (!bestK) continue;

        const k = bestK;
        const hs = strand === "+" ? a - k + 1 : a;
        const footprint = hay.slice(hs, hs + k);
        const anchored = primer.slice(m - k);
        // primer-orientation view of the site, for thermodynamics
        const site = strand === "+" ? footprint : reverseComplement(footprint);
        const mismatchFrom3: number[] = [];
        let extensionFactor = 1;
        for (let i = 0; i < k; i++) {
          if (anchored[i] !== site[i] || site[i] === "N") {
            const d = k - 1 - i;
            mismatchFrom3.push(d);
            extensionFactor *= mismatchExtensionFactor(d);
          }
        }
        // a tail continues past the anchored segment on the primer, and the
        // template continues too: score that end as a terminal mismatch by
        // including one base of each
        const flank = k < m && (strand === "+" ? hs > 0 : hs + k < hay.length);
        const d = flank
          ? siteDuplex(
              primer.slice(m - k - 1),
              strand === "+"
                ? hay.slice(hs - 1, hs + k)
                : reverseComplement(hay.slice(hs, hs + k + 1)),
            )
          : siteDuplex(anchored, site);
        const params: DuplexParams | null = d
          ? {
              dH: d.dH,
              dS: d.dS,
              length: d.pairs,
              gc: d.gc,
              selfComplementary: false,
            }
          : null;
        const tm = params ? tmFromParams(params, salt) : -Infinity;
        if ((bestMm > 0 || k < m) && tm < minTm) continue;
        const start = (((hs - pad) % L) + L) % L;
        found.push({
          primer: pi,
          strand,
          start,
          end: start + k,
          tail: m - k,
          mismatches: bestMm,
          mismatchFrom3: mismatchFrom3.sort((x, y) => x - y),
          extensionFactor,
          params,
          tm,
        });
      }
    }
    found.sort((x, y) => y.tm - x.tm);
    sites.push(...found.slice(0, cap));
  });
  return sites;
}

export type ProductKind = "target" | "off-target" | "primer-dimer";

export interface Product {
  id: string;
  kind: ProductKind;
  /** Forward-extending site (strand "+") and reverse-extending site ("-") */
  fwd: BindingSite;
  rev: BindingSite;
  /**
   * Top-strand coordinates of the primed region, [start, end) (may wrap if
   * circular). With 5' tails, length exceeds end − start by the tail lengths.
   */
  start: number;
  end: number;
  length: number;
  /** Amplicon sequence; primer sequences are incorporated at both ends */
  sequence: string;
  /** Index of the intended primer pair this product belongs to, if any */
  pair?: number;
  /** Target formed only through mismatched sites (no exact product for the pair) */
  mismatched?: boolean;
}

/** Most mismatches (both sites together) for a mismatched intended target */
export const MAX_TARGET_MISMATCHES = 4;

export interface ProductOptions {
  maxLength?: number;
  circular?: boolean;
  /** Primer index pairs that are meant to work together, e.g. [[0, 1]] */
  intendedPairs?: [number, number][];
}

/**
 * Pair every "+" site with every downstream "-" site within maxLength.
 * Any primer can pair with any primer (including itself), so single-primer
 * products are predicted too.
 */
export function predictProducts(
  template: string,
  primers: string[],
  sites: BindingSite[],
  opts: ProductOptions = {},
): Product[] {
  const maxLen = opts.maxLength ?? 15000;
  const L = template.length;
  const plus = sites.filter((s) => s.strand === "+");
  const minus = sites.filter((s) => s.strand === "-");
  const products: Product[] = [];
  const intended = opts.intendedPairs ?? [[0, 1]];

  for (const f of plus) {
    for (const r of minus) {
      let span = r.end - f.start;
      if (opts.circular) span = ((span % L) + L) % L || L;
      const pf = primers[f.primer]!;
      const pr = primers[r.primer]!;
      const kf = f.end - f.start;
      const kr = r.end - r.start;
      if (span < Math.max(kf, kr)) continue;
      // tails are copied in: the product carries both primers in full
      const length = span + f.tail + r.tail;
      if (length > maxLen) continue;

      const doubled = opts.circular ? template + template : template;
      const inner = doubled.slice(f.start + kf, f.start + span - kr);
      const sequence =
        span >= kf + kr
          ? pf + inner + reverseComplement(pr)
          : pf + reverseComplement(pr).slice(pf.length + pr.length - length);

      const perfect = f.mismatches === 0 && r.mismatches === 0;
      const pair = intended.findIndex(
        ([a, b]) =>
          (f.primer === a && r.primer === b) ||
          (f.primer === b && r.primer === a),
      );
      const isPair = pair >= 0;
      products.push({
        id: `${f.primer}${f.strand}${f.start}:${r.primer}${r.strand}${r.end}`,
        kind: perfect && isPair ? "target" : "off-target",
        pair: isPair ? pair : undefined,
        fwd: f,
        rev: r,
        start: f.start,
        end: opts.circular ? r.end % L : r.end,
        length,
        sequence,
      });
    }
  }
  // An intended pair with no exact product (a variant strain, an allele, a
  // degenerate design) still makes its target through mismatched sites:
  // promote the most extendable such product (≤ MAX_TARGET_MISMATCHES in
  // total) rather than reporting it as off-target
  intended.forEach((_, k) => {
    const mine = products.filter((x) => x.pair === k);
    if (mine.some((x) => x.kind === "target")) return;
    const best = mine
      .filter(
        (x) => x.fwd.mismatches + x.rev.mismatches <= MAX_TARGET_MISMATCHES,
      )
      .sort(
        (a, b) =>
          b.fwd.extensionFactor * b.rev.extensionFactor -
            a.fwd.extensionFactor * a.rev.extensionFactor ||
          a.fwd.mismatches +
            a.rev.mismatches -
            (b.fwd.mismatches + b.rev.mismatches) ||
          a.length - b.length,
      )[0];
    if (best) {
      best.kind = "target";
      best.mismatched = true;
    }
  });
  // Intended product first, then by size
  return products.sort(
    (a, b) =>
      (a.kind === "target" ? -1 : 0) - (b.kind === "target" ? -1 : 0) ||
      a.length - b.length,
  );
}
