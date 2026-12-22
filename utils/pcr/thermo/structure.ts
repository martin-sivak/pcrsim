// =============================================================================
// Primer secondary structure: hairpins, self-dimers and cross-dimers, as
// minimum-free-energy structures with the SantaLucia & Hicks (2004) energy
// model (see fold.ts for the algorithm and rules).
// =============================================================================

import { foldDimer, foldHairpin, type FoldResult } from "./fold";
import {
  KELVIN,
  deltaG,
  nnParams,
  saltEntropy,
  sodiumEquivalent,
  type DuplexParams,
  type SaltConditions,
} from "./nn";

export interface Structure {
  /** kcal/mol at the evaluation temperature (salt-corrected) */
  dG: number;
  /** Paired base pairs */
  pairs: number;
  /** True if a 3'-terminal base is paired, i.e. the structure is extendable */
  threePrime: boolean;
  /** Two-state Tm of the structure, °C */
  tm: number;
  /** Duplex parameters at 1 M NaCl, for Tm / fraction-bound calculations */
  params: DuplexParams;
  /** Monospace drawing of the structure */
  diagram: string[];
}

export interface DimerResult {
  /** Most stable structure overall */
  any: Structure | null;
  /** Most stable structure that pairs a 3'-terminal base */
  threePrime: Structure | null;
}

function toStructure(f: FoldResult | null, seqA: string): Structure | null {
  if (!f) return null;
  const gc =
    f.pairs.filter(([i]) => seqA[i] === "G" || seqA[i] === "C").length /
    f.pairs.length;
  return {
    dG: f.dG,
    pairs: f.pairs.length,
    threePrime: f.threePrime,
    tm: f.tm,
    params: {
      dH: f.dH,
      dS: f.dS1M,
      length: f.pairs.length,
      gc,
      selfComplementary: false,
    },
    diagram: f.diagram,
  };
}

/** Most stable dimer between a and b (both 5'→3') at tC */
export function dimer(
  a: string,
  b: string,
  c: SaltConditions,
  tC = 37,
): DimerResult {
  let any = toStructure(foldDimer(a, b, c, tC), a);
  const three = any?.threePrime
    ? any
    : toStructure(foldDimer(a, b, c, tC, true), a);
  // the symmetry penalty is applied after minimisation, so a slightly weaker
  // asymmetric structure that is not 3'-anchored is never searched for (at
  // most 0.43 kcal/mol is at stake); and a 3'-anchored
  // structure can come out more stable than the unrestricted one: it then
  // is the most stable structure
  if (three && (!any || three.dG < any.dG)) any = three;
  return { any, threePrime: three };
}

/** Most stable hairpin; `anchor3` restricts to hairpins that pair the 3' end */
export function hairpin(
  seq: string,
  c: SaltConditions,
  tC = 37,
  anchor3 = false,
): Structure | null {
  return toStructure(foldHairpin(seq, c, tC, anchor3), seq);
}

/** ΔG of the 3'-terminal pentamer duplex at tC, kcal/mol (salt-corrected) */
export function endStability(seq: string, c: SaltConditions, tC = 37): number {
  const p = nnParams(seq.slice(-5));
  const dS = p.dS + saltEntropy(4, sodiumEquivalent(c));
  return p.dH - ((tC + KELVIN) * dS) / 1000;
}

export interface ExtendableDimer {
  /** Primer whose 3' end is paired and gets extended (0 = a, 1 = b) */
  extended: 0 | 1;
  /** Continuous base pairs ending at that 3' end */
  run: number;
  /** ΔG37 of that continuous run alone, kcal/mol (salt-corrected) */
  dG: number;
  /** Parameters of the run, for occupancy */
  params: DuplexParams;
  /** Double-stranded product once the 3' end is extended across the partner */
  sequence: string;
}

/**
 * The part of a 3'-anchored dimer the polymerase can use: the continuous
 * helix ending at a primer's 3' end. Bulged or looped structures beyond it
 * are not counted towards stability (a 4 + 5 bp structure split by a bulge
 * is scored as its 4-bp terminal run), and the product sequence follows
 * from where the 3' end pairs, not from a contiguous-overlap assumption.
 */
// The run's ΔG uses the oligo nearest-neighbour parameters and salt
// correction on 3–6 bp helices, below their fitted lengths, and no dangling
// end on the inner side: a rough occupancy for seeding, not a precise value.
export function extendableDimer(
  a: string,
  b: string,
  c: SaltConditions,
): ExtendableDimer | null {
  const f = foldDimer(a, b, c, 37, true);
  if (!f) return null;
  const set = new Set(f.pairs.map(([i, j]) => `${i}:${j}`));
  const candidates: ExtendableDimer[] = [];
  for (const which of [0, 1] as const) {
    const [x, y] = which === 0 ? [a, b] : [b, a];
    // pairs as [index in x, index in y]
    const has = (i: number, j: number) =>
      which === 0 ? set.has(`${i}:${j}`) : set.has(`${j}:${i}`);
    const end = x.length - 1;
    const partner = f.pairs.find(([i, j]) => (which === 0 ? i : j) === end);
    if (!partner) continue;
    const j0 = which === 0 ? partner[1] : partner[0];
    let run = 0;
    while (end - run >= 0 && j0 + run < y.length && has(end - run, j0 + run))
      run++;
    if (run < 2) continue;
    const seg = x.slice(end - run + 1);
    let params = nnParams(seg);
    // a palindromic run is only a symmetric complex when both strands are
    // the same primer; for two different primers drop the −1.4 e.u.
    // symmetry term and the C_T (not C_T/4) convention nnParams applies
    if (a !== b && params.selfComplementary)
      params = { ...params, dS: params.dS + 1.4, selfComplementary: false };
    candidates.push({
      extended: which,
      run,
      dG: deltaG(params, 37, c),
      params,
      // x extended across y's 5' part: x + rc(y[0 .. j0))
      sequence: x + reverseComplementLocal(y.slice(0, j0)),
    });
  }
  return candidates.sort((p, q) => p.dG - q.dG)[0] ?? null;
}

const COMP: Record<string, string> = { A: "T", T: "A", G: "C", C: "G", N: "N" };
const reverseComplementLocal = (s: string) =>
  [...s]
    .reverse()
    .map((ch) => COMP[ch] ?? "N")
    .join("");
