// =============================================================================
// Primer report: intrinsic properties of each primer and of the pair, with
// plain-language warnings.
//
// Thresholds are design rules of thumb, not physical limits:
// - Length 18–30 nt, GC 40–60 %, ≤ 3 G/C in the last five 3' bases, no runs
//   of ≥ 5 identical bases: Dieffenbach, Lowe & Dveksler (1993) PCR Methods
//   Appl 3:S30–S37; PRIMER_MAX_POLY_X = 5 is also Primer3's default
//   (Untergasser et al. 2012 Nucleic Acids Res 40:e115).
// - Hairpin ΔG < −2 (3' end) / −3 (internal) and dimer ΔG < −5 (3' end) /
//   −6 kcal/mol (internal) at 37 °C: commonly used vendor guidance; treat as
//   indicative only. Structures are minimum-free-energy folds (fold.ts).
// - Primer Tm difference ≤ 5 °C.
// =============================================================================

import { gcFraction } from "./sequence";
import { primerTm, type SaltConditions } from "./thermo/nn";
import {
  dimer,
  endStability,
  hairpin,
  type DimerResult,
  type Structure,
} from "./thermo/structure";

export type Level = "info" | "warn" | "error";
export interface Warning {
  level: Level;
  text: string;
  /**
   * Mechanism warnings issued before the run (annealing, tails, template
   * structure, denaturation, extension). Their severity is reconciled with
   * the simulated outcome for primer pair `pair` afterwards.
   */
  topic?:
    | "anneal"
    | "tail"
    | "structure"
    | "denature"
    | "extension"
    | "inhibitor"
    | "chemistry";
  /** Primer pair the warning concerns; absent = the whole reaction */
  pair?: number;
  /** Estimated fraction of per-cycle efficiency this mechanism costs (0–1) */
  loss?: number;
  /** Acts only on the first copies (original template), not every cycle */
  early?: boolean;
  /** Within the model's stated uncertainty: never escalated beyond warn */
  borderline?: boolean;
}

export interface PrimerReport {
  seq: string;
  length: number;
  gc: number;
  tm: number;
  /** Tm of the part that pairs with the template, when the primer has a 5' tail */
  bindingTm?: number;
  hairpin: Structure | null;
  selfDimer: DimerResult;
  /** ΔG37 of the 3'-terminal pentamer, kcal/mol */
  endStability: number;
  /** G or C among the last five 3' bases */
  gcClamp: number;
  longestRun: number;
  warnings: Warning[];
}

export interface PairReport {
  crossDimer: DimerResult;
  tmDifference: number;
  warnings: Warning[];
}

const fmt = (x: number, d = 1) => x.toFixed(d);

function longestRun(seq: string): number {
  let best = 0;
  let run = 0;
  for (let i = 0; i < seq.length; i++) {
    run = i > 0 && seq[i] === seq[i - 1] ? run + 1 : 1;
    best = Math.max(best, run);
  }
  return best;
}

/** Longest dinucleotide repeat, in repeat units (e.g. ATATATAT = 4) */
function dinucleotideRepeat(seq: string): number {
  let best = 0;
  for (let start = 0; start < 2; start++) {
    let run = 1;
    for (let i = start + 2; i + 1 < seq.length; i += 2) {
      const same =
        seq.slice(i, i + 2) === seq.slice(i - 2, i) && seq[i] !== seq[i + 1];
      run = same ? run + 1 : 1;
      best = Math.max(best, run);
    }
  }
  return best;
}

export function analyzePrimer(
  seq: string,
  salt: SaltConditions,
  name = "Primer",
): PrimerReport {
  const tm = primerTm(seq, salt);
  const gc = gcFraction(seq);
  const hp = hairpin(seq, salt);
  const hp3 = hp?.threePrime ? hp : hairpin(seq, salt, 37, true);
  const sd = dimer(seq, seq, salt);
  const es = endStability(seq, salt);
  const clamp = [...seq.slice(-5)].filter((c) => c === "G" || c === "C").length;
  const run = longestRun(seq);
  const di = dinucleotideRepeat(seq);
  const w: Warning[] = [];

  if (seq.length < 18)
    w.push({
      level: "warn",
      text: `${name} is ${seq.length} nt; primers shorter than 18 nt are more likely to bind elsewhere.`,
    });
  if (seq.length > 30)
    w.push({
      level: "info",
      text: `${name} is ${seq.length} nt; long primers are more prone to secondary structure.`,
    });
  if (gc < 0.4 || gc > 0.6)
    w.push({
      level: "info",
      text: `${name} GC content is ${fmt(gc * 100, 0)} % (40–60 % is typical).`,
    });
  if (clamp > 3)
    w.push({
      level: "info",
      text: `${name} has ${clamp} G/C in its last five 3' bases; a very stable 3' end can prime at partly matching sites.`,
    });
  if (clamp === 0)
    w.push({
      level: "info",
      text: `${name} has no G or C in its last five 3' bases; a weak 3' end can lower priming efficiency.`,
    });
  if (run >= 5)
    w.push({
      level: "warn",
      text: `${name} has a run of ${run} identical bases, which favours slippage and mispriming.`,
    });
  if (di >= 4)
    w.push({
      level: "warn",
      text: `${name} has a dinucleotide repeat (${di}×), which favours mispriming.`,
    });
  if (hp3 && hp3.dG < -2)
    w.push({
      level: "warn",
      text: `${name} can fold back on its 3' end (hairpin ΔG ${fmt(hp3.dG)} kcal/mol at 37 °C, Tm ${fmt(hp3.tm)} °C) and prime on itself.`,
    });
  else if (hp) {
    if (hp.dG < -3)
      w.push({
        level: "warn",
        text: `${name} forms a hairpin (ΔG ${fmt(hp.dG)} kcal/mol at 37 °C) that competes with template binding.`,
      });
  }
  pushDimerWarnings(w, sd, `${name} can pair with itself`);
  return {
    seq,
    length: seq.length,
    gc,
    tm,
    hairpin: hp,
    selfDimer: sd,
    endStability: es,
    gcClamp: clamp,
    longestRun: run,
    warnings: w,
  };
}

function pushDimerWarnings(w: Warning[], d: DimerResult, subject: string) {
  if (d.threePrime && d.threePrime.dG < -5) {
    w.push({
      level: "warn",
      text: `${subject} at a 3' end (ΔG ${fmt(d.threePrime.dG)} kcal/mol at 37 °C): primer-dimer product is likely, especially at low template input.`,
    });
  } else if (d.any && d.any.dG < -6) {
    w.push({
      level: "info",
      text: `${subject} internally (ΔG ${fmt(d.any.dG)} kcal/mol at 37 °C); this sequesters some primer but is not extendable.`,
    });
  }
}

export function analyzePair(
  f: PrimerReport,
  r: PrimerReport,
  salt: SaltConditions,
  /** Tm of the template-binding parts, when primers carry 5' tails */
  bindingTm?: [number, number],
): PairReport {
  const cross = dimer(f.seq, r.seq, salt);
  const [tf, tr] = bindingTm ?? [f.tm, r.tm];
  const diff = Math.abs(tf - tr);
  const w: Warning[] = [];
  if (diff > 5)
    w.push({
      level: "warn",
      text: `Primer Tm values${bindingTm ? " (template-binding parts)" : ""} differ by ${fmt(diff)} °C; the annealing temperature that suits one primer will be too high or too permissive for the other.`,
    });
  pushDimerWarnings(w, cross, "Forward and reverse primers can pair");
  return { crossDimer: cross, tmDifference: diff, warnings: w };
}
