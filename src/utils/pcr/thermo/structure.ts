// =============================================================================
// Primer secondary structure: hairpins, self-dimers and cross-dimers.
//
// Method (phase 1): exhaustive search over ungapped Watson–Crick stems.
// - Stem stacks: SantaLucia (1998) unified NN set (see nn.ts), with the
//   SantaLucia 1998 entropy salt correction at the Na+-equivalent
//   concentration (von Ahsen 2001).
// - Duplex initiation for dimers: SantaLucia 1998 per-end initiation.
// - Hairpin loop initiation ΔG37: SantaLucia & Hicks (2004) Table 4, loops of
//   3–9 nt; longer loops extrapolated with the Jacobson–Stockmayer term
//   ΔG(n) = ΔG(9) + 2.44·R·T·ln(n/9) from the same paper.
// Limitations: no internal loops, bulges, mismatches, dangling ends or
// coaxial stacking, so ΔG is a lower bound on |ΔG| only for the single best
// stem. Phase 2 replaces this with minimum-free-energy folding.
// =============================================================================

import { complement } from "../sequence";
import {
  KELVIN,
  NN_WC,
  R,
  saltEntropy,
  sodiumEquivalent,
  type SaltConditions,
} from "./nn";

/** ΔG37 (kcal/mol) for hairpin loop initiation, SantaLucia & Hicks 2004 */
const HAIRPIN_LOOP: Record<number, number> = {
  3: 3.5,
  4: 3.5,
  5: 3.3,
  6: 4.0,
  7: 4.2,
  8: 4.3,
  9: 4.5,
};

export function hairpinLoopDG(n: number, tC = 37): number {
  const t = tC + KELVIN;
  const at37 =
    n <= 9
      ? HAIRPIN_LOOP[n]!
      : HAIRPIN_LOOP[9]! + (2.44 * R * 310.15 * Math.log(n / 9)) / 1000;
  // loop initiation is treated as purely entropic, so it scales with T
  return (at37 * t) / 310.15;
}

const INIT = (b: string): [number, number] =>
  b === "G" || b === "C" ? [0.1, -2.8] : [2.3, 4.1];

/** ΔG of a contiguous WC stem whose top strand is `top`, at tC */
function stemDG(
  top: string,
  tC: number,
  naM: number,
  intermolecular: boolean,
): number {
  let dH = 0;
  let dS = 0;
  for (let i = 0; i < top.length - 1; i++) {
    const p = NN_WC[top.slice(i, i + 2)]!;
    dH += p[0];
    dS += p[1];
  }
  if (intermolecular) {
    const a = INIT(top[0]!);
    const b = INIT(top[top.length - 1]!);
    dH += a[0] + b[0];
    dS += a[1] + b[1];
  }
  dS += saltEntropy(top.length - 1, naM);
  return dH - ((tC + KELVIN) * dS) / 1000;
}

export interface Structure {
  /** kcal/mol at the evaluation temperature */
  dG: number;
  /** Paired base pairs */
  pairs: number;
  /** True if a 3'-terminal base is paired, i.e. the structure is extendable */
  threePrime: boolean;
  /** Paired bases read 5'→3' on the first strand */
  stem: string;
  /** Monospace drawing of the structure */
  diagram: string[];
}

export interface DimerResult {
  any: Structure | null;
  threePrime: Structure | null;
}

/**
 * Best ungapped duplex between a and b (both 5'→3'), antiparallel.
 * Returns the most stable stem overall and the most stable stem that pairs
 * the 3'-terminal base of either strand.
 */
export function dimer(
  a: string,
  b: string,
  c: SaltConditions,
  tC = 37,
): DimerResult {
  const naM = sodiumEquivalent(c);
  const br = [...b].reverse().join(""); // 3'→5'
  const comp = complement(a);
  let best: Structure | null = null;
  let best3: Structure | null = null;
  // a[i] faces br[i + k]
  for (let k = -(a.length - 1); k < br.length; k++) {
    let i = Math.max(0, -k);
    const end = Math.min(a.length, br.length - k);
    while (i < end) {
      if (comp[i] !== br[i + k]) {
        i++;
        continue;
      }
      let j = i;
      while (j < end && comp[j] === br[j + k]) j++;
      const len = j - i;
      if (len >= 2) {
        const dG = stemDG(a.slice(i, j), tC, naM, true);
        const threePrime = j === a.length || i + k === 0;
        const s: Structure = {
          dG,
          pairs: len,
          threePrime,
          stem: a.slice(i, j),
          diagram: [],
        };
        if (!best || dG < best.dG)
          best = { ...s, diagram: drawDuplex(a, br, k, i, j) };
        if (threePrime && (!best3 || dG < best3.dG))
          best3 = { ...s, diagram: drawDuplex(a, br, k, i, j) };
      }
      i = j;
    }
  }
  return { any: best, threePrime: best3 };
}

/** a (5'→3') on top, b reversed (3'→5') below, with a[i] above br[i + k] */
function drawDuplex(
  a: string,
  br: string,
  k: number,
  i0: number,
  i1: number,
): string[] {
  const offB = Math.max(0, -k);
  const offA = offB + k;
  let bars = " ".repeat(3 + offA);
  for (let i = 0; i < i1; i++) bars += i >= i0 ? "|" : " ";
  return [
    " ".repeat(offA) + "5'-" + a + "-3'",
    bars,
    " ".repeat(offB) + "3'-" + br + "-5'",
  ];
}

/** Most stable hairpin (stem ≥ 2 bp, loop ≥ 3 nt) in seq, 5'→3' */
export function hairpin(
  seq: string,
  c: SaltConditions,
  tC = 37,
): Structure | null {
  const naM = sodiumEquivalent(c);
  const n = seq.length;
  const comp = complement(seq);
  let best: Structure | null = null;
  for (let i = 0; i < n; i++) {
    for (let j = n - 1; j > i + 3; j--) {
      // only start at the outermost pair of a stem
      if (comp[i] !== seq[j]) continue;
      if (i > 0 && j < n - 1 && comp[i - 1] === seq[j + 1]) continue;
      let len = 0;
      while (i + len < j - len && comp[i + len] === seq[j - len]) len++;
      // shrink until the loop is at least 3 nt
      while (len > 0 && j - len - (i + len) + 1 < 3) len--;
      if (len < 2) continue;
      const loop = j - len - (i + len) + 1;
      const dG =
        stemDG(seq.slice(i, i + len), tC, naM, false) + hairpinLoopDG(loop, tC);
      if (!best || dG < best.dG) {
        best = {
          dG,
          pairs: len,
          threePrime: j === n - 1,
          stem: seq.slice(i, i + len),
          diagram: drawHairpin(seq, i, j, len),
        };
      }
    }
  }
  return best;
}

function drawHairpin(seq: string, i: number, j: number, len: number): string[] {
  const marks = [...seq].map((_, k) =>
    (k >= i && k < i + len) || (k > j - len && k <= j) ? "|" : " ",
  );
  return ["5'-" + seq + "-3'", "   " + marks.join("").trimEnd()];
}

/** ΔG of the 3'-terminal pentamer duplex (Primer3's "end stability"), kcal/mol */
export function endStability(seq: string, c: SaltConditions, tC = 37): number {
  const tail = seq.slice(-5);
  return stemDG(tail, tC, sodiumEquivalent(c), true);
}
