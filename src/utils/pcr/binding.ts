// =============================================================================
// Primer binding-site search and product prediction.
//
// Each primer is compared ungapped against both strands of the template,
// allowing up to `maxMismatches` substitutions. Mismatches near the 3' end
// are weighted: the polymerase extends a primer with a mismatched 3'
// terminus far less efficiently. The per-position factors below are coarse
// summaries of measured effects: a 3'-terminal mismatch delays qPCR by
// roughly 0–7 cycles depending on the mismatch type, internal mismatches by
// much less (Kwok et al. 1990 Nucleic Acids Res 18:999; Stadhouders et al.
// 2010 J Mol Diagn 12:109). We do not model mismatch type, only position.
// Gaps (indels) are not considered. Duplex stability of mismatched sites uses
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
 * Relative extension efficiency for one mismatch at distance d from the
 * 3' end (d = 0 is the 3'-terminal base). Assumed values, chosen to span the
 * ranges reported by Stadhouders 2010 (terminal ≈ 2^-4, penultimate ≈ 2^-2).
 */
export function mismatchExtensionFactor(d: number): number {
  if (d === 0) return 0.06;
  if (d === 1) return 0.25;
  if (d === 2) return 0.5;
  if (d <= 4) return 0.75;
  return 1;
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
    // circular templates: search across the origin as well
    const hay = opts.circular ? template + template.slice(0, m - 1) : template;
    const last = opts.circular ? L : L - m + 1;
    const rc = reverseComplement(primer);
    const found: BindingSite[] = [];

    for (const strand of ["+", "-"] as const) {
      const needle = strand === "+" ? primer : rc;
      for (let s = 0; s < last; s++) {
        let mm = 0;
        for (let i = 0; i < m && mm <= maxMm; i++) {
          if (needle[i] !== hay[s + i] || hay[s + i] === "N") mm++;
        }
        if (mm > maxMm) continue;

        const footprint = hay.slice(s, s + m);
        // primer-orientation view of the site, for thermodynamics
        const site = strand === "+" ? footprint : reverseComplement(footprint);
        const mismatchFrom3: number[] = [];
        let extensionFactor = 1;
        for (let i = 0; i < m; i++) {
          if (primer[i] !== site[i]) {
            const d = m - 1 - i;
            mismatchFrom3.push(d);
            extensionFactor *= mismatchExtensionFactor(d);
          }
        }
        const d = siteDuplex(primer, site);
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
        if (mm > 0 && tm < minTm) continue;
        found.push({
          primer: pi,
          strand,
          start: s,
          end: s + m,
          mismatches: mm,
          mismatchFrom3: mismatchFrom3.sort((a, b) => a - b),
          extensionFactor,
          params,
          tm,
        });
      }
    }
    found.sort((a, b) => b.tm - a.tm);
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
  /** Top-strand coordinates of the amplicon, [start, end) (may wrap if circular) */
  start: number;
  end: number;
  length: number;
  /** Amplicon sequence; primer sequences are incorporated at both ends */
  sequence: string;
  /** Index of the intended primer pair this product belongs to, if any */
  pair?: number;
}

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
      let length = r.end - f.start;
      if (opts.circular) length = ((length % L) + L) % L || L;
      if (length > maxLen) continue;
      const pf = primers[f.primer]!;
      const pr = primers[r.primer]!;
      if (length < Math.max(pf.length, pr.length)) continue;

      const doubled = opts.circular ? template + template : template;
      const inner = doubled.slice(
        f.start + pf.length,
        f.start + length - pr.length,
      );
      const sequence =
        length >= pf.length + pr.length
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
  // Intended product first, then by size
  return products.sort(
    (a, b) =>
      (a.kind === "target" ? -1 : 0) - (b.kind === "target" ? -1 : 0) ||
      a.length - b.length,
  );
}
