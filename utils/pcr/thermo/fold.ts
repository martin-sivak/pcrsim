// =============================================================================
// Minimum-free-energy secondary structure for primers: hairpins (one strand)
// and dimers (two strands), with the SantaLucia & Hicks (2004) DNA energy
// model (params2004.ts).
//
// Algorithm: Zuker-style dynamic programming (Zuker & Stiegler 1981 Nucleic
// Acids Res 9:133) restricted to structures without multibranch loops, which
// is adequate for oligonucleotides (≲ 60 nt). Energy rules, following
// SantaLucia & Hicks 2004:
//   helix          Watson–Crick nearest-neighbour stacks
//   1×1 loop       two single-mismatch stacks
//   bulge, 1 nt    bulge initiation + the stack across the bulge
//   bulge, > 1 nt  bulge initiation + terminal AT penalties
//   internal loop  initiation(n) + 0.3 kcal/mol·|n1 − n2| asymmetry +
//                  terminal mismatches at both closing pairs
//   hairpin loop   initiation(n) + terminal mismatch (n > 3) or
//                  AT penalty (n = 3); tetra/triloop bonuses not applied
//   duplex ends    terminal mismatch if both strands overhang, dangling end
//                  if one does, plus terminal AT penalty (2.2, 6.9)
//   initiation     ΔH 0.2 kcal/mol, ΔS −5.7 cal/(K·mol) (dimers only)
//   salt           ΔS += 0.368·ln[Na+]eq per base-pair step (SantaLucia
//                  1998), [Na+]eq from von Ahsen et al. 2001
// Loops are capped at 30 unpaired nucleotides.
// The structure with the lowest ΔG at temperature T is returned. Primer3's
// thal instead selects the structure with the highest Tm, so results can
// differ slightly when two structures compete.
// =============================================================================

import { complement } from "../sequence";
import {
  KELVIN,
  saltEntropy,
  sodiumEquivalent,
  type SaltConditions,
} from "./nn";
import {
  DANGLE3,
  DANGLE5,
  LOOPS,
  STACK,
  STACK_MM,
  TSTACK,
  TSTACK2,
  type HS,
} from "./params2004";

const MAX_LOOP = 30;
const AT_PENALTY: HS = [2.2, 6.9];
const DUPLEX_INIT: HS = [0.2, -5.7];
const SYMMETRY_DS = -1.4;
const WC_PAIR: Record<string, string> = { A: "T", T: "A", G: "C", C: "G" };
const isWC = (x: string, y: string) => WC_PAIR[x] === y;
/** Internal loop asymmetry: 0.3 kcal/mol per nt, entropic (as ΔS at 37 °C) */
const ASYM_DS = -300 / 310.15;

const PAIRS = new Set(["AT", "TA", "CG", "GC"]);
const pairs = (x: string, y: string) => PAIRS.has(x + y);
const isAT = (x: string, y: string) =>
  (x === "A" && y === "T") || (x === "T" && y === "A");

/** XY_ZW and WZ_YX describe the same 2×2 block read from the other strand */
function lookup(
  t: Record<string, HS>,
  top: string,
  bottom: string,
): HS | undefined {
  return (
    t[`${top}_${bottom}`] ?? t[`${bottom[1]}${bottom[0]}_${top[1]}${top[0]}`]
  );
}

// Dangling ends next to a pair X (top) · Y (bottom); see params2004.ts keys
const dangleRightTop = (x: string, d: string, y: string) =>
  DANGLE3[`${x}${d}_${y}`];
const dangleRightBottom = (x: string, y: string, d: string) =>
  DANGLE5[`${x}_${y}${d}`];
const dangleLeftTop = (d: string, x: string, y: string) =>
  DANGLE5[`${y}_${x}${d}`];
const dangleLeftBottom = (d: string, x: string, y: string) =>
  DANGLE3[`${y}${d}_${x}`];

class Acc {
  constructor(
    public dH = 0,
    public dS = 0,
  ) {}
  add(t: HS | undefined | null): this {
    if (t) {
      this.dH += t[0];
      this.dS += t[1];
    }
    return this;
  }
}

export interface FoldResult {
  /** ΔG at the evaluation temperature, kcal/mol (salt-corrected) */
  dG: number;
  /** ΔH kcal/mol and ΔS cal/(K·mol), including salt correction */
  dH: number;
  dS: number;
  /** ΔS without the salt term (1 M NaCl), for Tm calculations elsewhere */
  dS1M: number;
  /** Paired positions: [index in strand A, index in strand B] (5'→3' indices) */
  pairs: [number, number][];
  /** True if the 3'-terminal base of A or B is paired (extendable) */
  threePrime: boolean;
  /** Structure Tm at the oligo concentration (°C), two-state */
  tm: number;
  diagram: string[];
}

interface Cell {
  g: number;
  h: number;
  s: number;
  /** salt steps (base-pair steps) */
  n: number;
  prev: number; // packed predecessor index, −1 = start
}

const INF_CELL: Cell = { g: Infinity, h: 0, s: 0, n: 0, prev: -1 };

/**
 * Energy of the step from pair (i0,j0) to pair (i1,j1) in a two-column
 * layout where `top[i]` faces `bot[j]` (bot written 3'→5'). Returns null if
 * the step is not allowed.
 */
function stepEnergy(
  top: string,
  bot: string,
  i0: number,
  j0: number,
  i1: number,
  j1: number,
): Acc | null {
  const di = i1 - i0 - 1;
  const dj = j1 - j0 - 1;
  const a = new Acc();
  if (di === 0 && dj === 0) {
    const t = lookup(STACK, top[i0]! + top[i1]!, bot[j0]! + bot[j1]!);
    return t ? a.add(t) : null;
  }
  if (di === 0 || dj === 0) {
    const L = di + dj;
    const loop = LOOPS.bulge[L - 1];
    if (!loop) return null;
    a.add(loop);
    if (L === 1) {
      const t = lookup(STACK, top[i0]! + top[i1]!, bot[j0]! + bot[j1]!);
      if (!t) return null;
      return a.add(t);
    }
    if (isAT(top[i0]!, bot[j0]!)) a.add(AT_PENALTY);
    if (isAT(top[i1]!, bot[j1]!)) a.add(AT_PENALTY);
    return a;
  }
  if (di === 1 && dj === 1) {
    const m1 = lookup(
      STACK_MM,
      top[i0]! + top[i0 + 1]!,
      bot[j0]! + bot[j0 + 1]!,
    );
    const m2 = lookup(
      STACK_MM,
      top[i1 - 1]! + top[i1]!,
      bot[j1 - 1]! + bot[j1]!,
    );
    if (!m1 || !m2) return null;
    return a.add(m1).add(m2);
  }
  const L = di + dj;
  const loop = LOOPS.internal[L - 1];
  if (!loop) return null;
  a.add(loop);
  a.add(lookup(TSTACK, top[i0]! + top[i0 + 1]!, bot[j0]! + bot[j0 + 1]!));
  a.add(lookup(TSTACK, top[i1 - 1]! + top[i1]!, bot[j1 - 1]! + bot[j1]!));
  a.dS += ASYM_DS * Math.abs(di - dj);
  return a;
}

/** Left end of a helix whose first pair is (i,j): overhangs at i−1 / j−1 */
/**
 * How a duplex end with both strands overhanging is scored. "santalucia":
 * one terminal mismatch (SantaLucia & Hicks 2004). "primer3": the more
 * stable of that and the two dangling ends summed, as Primer3's thal does
 * for dimers; used only to explain the benchmark difference. This emulation
 * may open a terminal Watson–Crick pair to score two dangles; we have not
 * confirmed thal does exactly that.
 */
export type EndRule = "santalucia" | "primer3";
const g37 = (v: readonly [number, number]) => v[0] - (310.15 * v[1]) / 1000;
const sumDangles = (
  x?: readonly [number, number],
  y?: readonly [number, number],
): readonly [number, number] | null =>
  x && y ? [x[0] + y[0], x[1] + y[1]] : null;

function leftEnd(
  top: string,
  bot: string,
  i: number,
  j: number,
  a: Acc,
  rule: EndRule = "santalucia",
) {
  const t = i > 0 ? top[i - 1]! : null;
  const b = j > 0 ? bot[j - 1]! : null;
  if (t && b) {
    const tm =
      // overhangs that could pair are not a mismatch: the helix would
      // simply continue, so score them as a dangle, not a WC tstack entry
      rule === "santalucia" && isWC(t, b)
        ? undefined
        : lookup(TSTACK2, t + top[i]!, b + bot[j]!);
    if (rule === "primer3") {
      const two = sumDangles(
        dangleLeftTop(t, top[i]!, bot[j]!),
        dangleLeftBottom(b, top[i]!, bot[j]!),
      );
      if (two && (!tm || g37(two) < g37(tm))) return a.add(two);
    }
    if (tm) return a.add(tm);
    // both overhang but they pair: count the stronger single dangle
    const d1 = dangleLeftTop(t, top[i]!, bot[j]!);
    const d2 = dangleLeftBottom(b, top[i]!, bot[j]!);
    return a.add(
      d1 && d2
        ? d1[0] - (310.15 * d1[1]) / 1000 < d2[0] - (310.15 * d2[1]) / 1000
          ? d1
          : d2
        : (d1 ?? d2),
    );
  }
  if (t) return a.add(dangleLeftTop(t, top[i]!, bot[j]!));
  if (b) return a.add(dangleLeftBottom(b, top[i]!, bot[j]!));
  return a;
}

/** Right end of a helix whose last pair is (i,j) */
function rightEnd(
  top: string,
  bot: string,
  i: number,
  j: number,
  a: Acc,
  rule: EndRule = "santalucia",
) {
  const t = i + 1 < top.length ? top[i + 1]! : null;
  const b = j + 1 < bot.length ? bot[j + 1]! : null;
  if (t && b) {
    const tm =
      // overhangs that could pair are not a mismatch: the helix would
      // simply continue, so score them as a dangle, not a WC tstack entry
      rule === "santalucia" && isWC(t, b)
        ? undefined
        : lookup(TSTACK2, top[i]! + t, bot[j]! + b);
    if (rule === "primer3") {
      const two = sumDangles(
        dangleRightTop(top[i]!, t, bot[j]!),
        dangleRightBottom(top[i]!, bot[j]!, b),
      );
      if (two && (!tm || g37(two) < g37(tm))) return a.add(two);
    }
    if (tm) return a.add(tm);
    const d1 = dangleRightTop(top[i]!, t, bot[j]!);
    const d2 = dangleRightBottom(top[i]!, bot[j]!, b);
    return a.add(
      d1 && d2
        ? d1[0] - (310.15 * d1[1]) / 1000 < d2[0] - (310.15 * d2[1]) / 1000
          ? d1
          : d2
        : (d1 ?? d2),
    );
  }
  if (t) return a.add(dangleRightTop(top[i]!, t, bot[j]!));
  if (b) return a.add(dangleRightBottom(top[i]!, bot[j]!, b));
  return a;
}

const gAt = (h: number, s: number, T: number) => h - (T * s) / 1000;

/**
 * Most stable duplex between A and B (both 5'→3').
 * `anchor3`: only return structures that pair the 3'-terminal base of A or B.
 */
export function foldDimer(
  A: string,
  B: string,
  c: SaltConditions,
  tC = 37,
  anchor3 = false,
  endRule: EndRule = "santalucia",
): FoldResult | null {
  const top = A;
  const bot = [...B].reverse().join(""); // 3'→5', bot[j] faces top[i]
  const n = top.length;
  const m = bot.length;
  const T = tC + KELVIN;
  const saltStep = saltEntropy(1, sodiumEquivalent(c));

  // E[k][i*m+j]: k = 0 free start, k = 1 start pinned at j = 0 (B's 3' end)
  const run = (pinB3: boolean) => {
    const E: Cell[] = new Array(n * m);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < m; j++) {
        if (!pairs(top[i]!, bot[j]!)) {
          E[i * m + j] = INF_CELL;
          continue;
        }
        let best: Cell = INF_CELL;
        if (!pinB3 || j === 0) {
          const a = new Acc().add(DUPLEX_INIT);
          if (isAT(top[i]!, bot[j]!)) a.add(AT_PENALTY);
          leftEnd(top, bot, i, j, a, endRule);
          best = { g: gAt(a.dH, a.dS, T), h: a.dH, s: a.dS, n: 0, prev: -1 };
        }
        for (let i0 = i - 1; i0 >= 0 && i - i0 - 1 <= MAX_LOOP; i0--) {
          for (
            let j0 = j - 1;
            j0 >= 0 && i - i0 - 1 + (j - j0 - 1) <= MAX_LOOP;
            j0--
          ) {
            const p = E[i0 * m + j0]!;
            if (p.g === Infinity) continue;
            const st = stepEnergy(top, bot, i0, j0, i, j);
            if (!st) continue;
            const h = p.h + st.dH;
            const s = p.s + st.dS + saltStep;
            const g = gAt(h, s, T);
            if (g < best.g) best = { g, h, s, n: p.n + 1, prev: i0 * m + j0 };
          }
        }
        E[i * m + j] = best;
      }
    }
    return E;
  };

  const finish = (E: Cell[], filter: (i: number, j: number) => boolean) => {
    let best: {
      g: number;
      h: number;
      s: number;
      n: number;
      idx: number;
    } | null = null;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < m; j++) {
        const e = E[i * m + j]!;
        if (e.g === Infinity || !filter(i, j)) continue;
        const a = new Acc(e.h, e.s);
        if (isAT(top[i]!, bot[j]!)) a.add(AT_PENALTY);
        rightEnd(top, bot, i, j, a, endRule);
        const g = gAt(a.dH, a.dS, T);
        if (!best || g < best.g)
          best = { g, h: a.dH, s: a.dS, n: e.n, idx: i * m + j };
      }
    }
    return best;
  };

  const E0 = run(false);
  let best = anchor3 ? finish(E0, (i) => i === n - 1) : finish(E0, () => true);
  let table = E0;
  if (anchor3) {
    const E1 = run(true);
    const b1 = finish(E1, () => true);
    if (b1 && (!best || b1.g < best.g)) {
      best = b1;
      table = E1;
    }
  }
  if (!best) return null;

  const path: [number, number][] = [];
  for (let idx = best.idx; idx >= 0; idx = table[idx]!.prev)
    path.unshift([Math.floor(idx / m), idx % m]);
  const pairsAB = path.map(([i, j]) => [i, m - 1 - j] as [number, number]);
  const threePrime = path.at(-1)![0] === n - 1 || path[0]![1] === 0;
  const saltS = saltStep * best.n;
  // A self-dimer paired symmetrically (i·j and j·i both present, as in a
  // palindrome) has a twofold rotational symmetry: −1.4 e.u. (SantaLucia
  // 1998). Primer3's thal omits it.
  const keys = new Set(pairsAB.map(([i, j]) => `${i}:${j}`));
  const symmetric = A === B && pairsAB.every(([i, j]) => keys.has(`${j}:${i}`));
  const dS = best.s + (symmetric ? SYMMETRY_DS : 0);
  return {
    dG: symmetric ? best.h - (T * dS) / 1000 : best.g,
    dH: best.h,
    dS,
    dS1M: dS - saltS,
    pairs: pairsAB,
    threePrime,
    tm: structureTm(best.h, dS, c, true, A === B),
    diagram: drawAlignment(top, bot, path, "5'", "3'"),
  };
}

/** Most stable hairpin of S (5'→3'). `anchor3`: 3'-terminal base must pair. */
export function foldHairpin(
  S: string,
  c: SaltConditions,
  tC = 37,
  anchor3 = false,
): FoldResult | null {
  const n = S.length;
  const T = tC + KELVIN;
  const saltStep = saltEntropy(1, sodiumEquivalent(c));
  // As a two-column layout: top = S, bottom = S reversed; pair (i, j) with
  // i < j means S[i]·S[j]; in bottom coordinates j maps to n−1−j.
  const bot = [...S].reverse().join("");
  const H: Cell[] = new Array(n * n).fill(INF_CELL);
  const at = (i: number, j: number) => H[i * n + j]!;

  for (let span = 4; span < n; span++) {
    for (let i = 0; i + span < n; i++) {
      const j = i + span;
      if (!pairs(S[i]!, S[j]!)) continue;
      let best: Cell = INF_CELL;
      // hairpin loop
      const L = j - i - 1;
      const loop = LOOPS.hairpin[Math.min(L, MAX_LOOP) - 1];
      if (loop) {
        const a = new Acc().add(loop);
        // loops beyond the table: ΔG(n) = ΔG(30) + 2.44·R·T·ln(n/30),
        // all entropic (SantaLucia & Hicks 2004)
        if (L > MAX_LOOP) a.add([0, -2.44 * 1.987 * Math.log(L / MAX_LOOP)]);
        if (L > 3) a.add(lookup(TSTACK2, S[i]! + S[i + 1]!, S[j]! + S[j - 1]!));
        else if (isAT(S[i]!, S[j]!)) a.add(AT_PENALTY);
        best = { g: gAt(a.dH, a.dS, T), h: a.dH, s: a.dS, n: 0, prev: -1 };
      }
      // stacks, bulges and internal loops to an inner pair (k, l)
      for (let k = i + 1; k < j && k - i - 1 <= MAX_LOOP; k++) {
        for (
          let l = j - 1;
          l > k + 3 && k - i - 1 + (j - l - 1) <= MAX_LOOP;
          l--
        ) {
          const p = at(k, l);
          if (p.g === Infinity) continue;
          // in layout coordinates: top i→k, bottom (n−1−j)→(n−1−l)
          const st = stepEnergy(S, bot, i, n - 1 - j, k, n - 1 - l);
          if (!st) continue;
          const h = p.h + st.dH;
          const s = p.s + st.dS + saltStep;
          const g = gAt(h, s, T);
          if (g < best.g) best = { g, h, s, n: p.n + 1, prev: k * n + l };
        }
      }
      H[i * n + j] = best;
    }
  }

  let best: { g: number; h: number; s: number; n: number; idx: number } | null =
    null;
  for (let i = 0; i < n; i++) {
    for (let j = i + 4; j < n; j++) {
      const e = at(i, j);
      if (e.g === Infinity || (anchor3 && j !== n - 1)) continue;
      const a = new Acc(e.h, e.s);
      if (isAT(S[i]!, S[j]!)) a.add(AT_PENALTY);
      // exterior overhangs S[i−1] (top, left) and S[j+1] (bottom, left)
      leftEnd(S, bot, i, n - 1 - j, a);
      const g = gAt(a.dH, a.dS, T);
      if (!best || g < best.g)
        best = { g, h: a.dH, s: a.dS, n: e.n, idx: i * n + j };
    }
  }
  if (!best || best.g >= 0) return null;

  const path: [number, number][] = [];
  for (let idx = best.idx; idx >= 0; idx = H[idx]!.prev)
    path.push([Math.floor(idx / n), idx % n]);
  const saltS = saltStep * best.n;
  const outer = path[0]!;
  const inner = path.at(-1)!;
  return {
    dG: best.g,
    dH: best.h,
    dS: best.s,
    dS1M: best.s - saltS,
    pairs: path,
    threePrime: outer[1] === n - 1,
    tm: structureTm(best.h, best.s, c, false),
    diagram: drawHairpin(S, path, inner),
  };
}

/** Two-state Tm: intramolecular ΔH/ΔS, or bimolecular with C_T/4 */
/**
 * Two-state Tm of a structure. Bimolecular: C_T/4 for two different
 * strands; C_T for two copies of the same strand (2A ⇌ A₂ is half formed
 * when [A₂] = C_T/4 and [A] = C_T/2, so K = 1/C_T), palindromic or not.
 * Primer3 uses C_T only for fully self-complementary oligos.
 */
function structureTm(
  dH: number,
  dS: number,
  c: SaltConditions,
  bimolecular: boolean,
  identical = false,
): number {
  const conc = bimolecular
    ? Math.log((c.oligoNm * 1e-9) / (identical ? 1 : 4)) * 1.987
    : 0;
  const t = (dH * 1000) / (dS + conc);
  return t > 0 ? t - KELVIN : -Infinity;
}

/** Aligned drawing of a two-column structure (top 5'→3', bottom 3'→5') */
function drawAlignment(
  top: string,
  bot: string,
  path: [number, number][],
  l: string,
  r: string,
): string[] {
  let t = "";
  let b = "";
  let bars = "";
  const [i0, j0] = path[0]!;
  const lead = Math.max(i0, j0);
  t += " ".repeat(lead - i0) + top.slice(0, i0);
  b += " ".repeat(lead - j0) + bot.slice(0, j0);
  bars += " ".repeat(lead);
  path.forEach(([i, j], k) => {
    if (k > 0) {
      const [pi, pj] = path[k - 1]!;
      const ti = top.slice(pi + 1, i);
      const bj = bot.slice(pj + 1, j);
      const w = Math.max(ti.length, bj.length);
      t += ti.padEnd(w, "-");
      b += bj.padEnd(w, "-");
      bars += " ".repeat(w);
    }
    t += top[i];
    b += bot[j];
    bars += "|";
  });
  const [iL, jL] = path.at(-1)!;
  t += top.slice(iL + 1);
  b += bot.slice(jL + 1);
  return [`${l}-${t}-${r}`, `   ${bars}`, `${r}-${b}-${l}`];
}

function drawHairpin(
  S: string,
  path: [number, number][],
  inner: [number, number],
): string[] {
  // 5' arm on top, 3' arm reversed below, loop written at the right
  const top = S.slice(0, inner[0] + 1);
  const botFull = [...S.slice(inner[1])].reverse().join("");
  const n = S.length;
  const p2 = path.map(([i, j]) => [i, n - 1 - j] as [number, number]);
  const lines = drawAlignment(top, botFull, p2, "5'", "3'");
  const loop = S.slice(inner[0] + 1, inner[1]);
  lines[0] =
    lines[0]!.replace(/-3'$/, "") +
    "·" +
    loop.slice(0, Math.ceil(loop.length / 2));
  lines[2] =
    lines[2]!.replace(/-5'$/, "") +
    "·" +
    [...loop.slice(Math.ceil(loop.length / 2))].reverse().join("");
  lines[0] = lines[0]!.replace(/^5'-/, "5'-");
  lines[2] = lines[2]!.replace(/^3'-/, "3'-");
  return lines;
}

/**
 * Thermodynamics of a primer bound to a template site in a fixed, ungapped
 * register, with mismatches scored by the 2004 mismatch/loop parameters.
 * `site` is the sequence the primer would match perfectly (same
 * orientation). Returns ΔH and ΔS at 1 M NaCl (no salt term) plus pair
 * count, so the result plugs into the Tm/Owczarzy machinery in nn.ts.
 */
export function siteDuplex(
  primer: string,
  site: string,
): { dH: number; dS: number; pairs: number; gc: number } | null {
  const top = primer;
  const bot = complement(site); // faces primer position by position, 3'→5'
  const idx: number[] = [];
  for (let i = 0; i < top.length; i++) if (pairs(top[i]!, bot[i]!)) idx.push(i);
  if (idx.length < 2) return null;
  const a = new Acc().add(DUPLEX_INIT);
  const first = idx[0]!;
  const last = idx.at(-1)!;
  if (isAT(top[first]!, bot[first]!)) a.add(AT_PENALTY);
  leftEnd(top, bot, first, first, a);
  for (let k = 1; k < idx.length; k++) {
    const st = stepEnergy(top, bot, idx[k - 1]!, idx[k - 1]!, idx[k]!, idx[k]!);
    if (!st) return null;
    a.dH += st.dH;
    a.dS += st.dS;
  }
  if (isAT(top[last]!, bot[last]!)) a.add(AT_PENALTY);
  rightEnd(top, bot, last, last, a);
  const gc =
    idx.filter((i) => top[i] === "G" || top[i] === "C").length / idx.length;
  return { dH: a.dH, dS: a.dS, pairs: idx.length, gc };
}
