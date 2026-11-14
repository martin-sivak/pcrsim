// =============================================================================
// Primer secondary structure: hairpins, self-dimers and cross-dimers, as
// minimum-free-energy structures with the SantaLucia & Hicks (2004) energy
// model (see fold.ts for the algorithm and rules).
// =============================================================================

import { foldDimer, foldHairpin, type FoldResult } from "./fold";
import {
  KELVIN,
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
  const any = toStructure(foldDimer(a, b, c, tC), a);
  const three = any?.threePrime
    ? any
    : toStructure(foldDimer(a, b, c, tC, true), a);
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
