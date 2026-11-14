// =============================================================================
// End-to-end simulation: parse inputs → primer report → binding search →
// product prediction → kinetics → plain-language warnings.
// =============================================================================

import {
  analyzePair,
  analyzePrimer,
  type PairReport,
  type PrimerReport,
  type Warning,
} from "./analysis";
import { findBindingSites, predictProducts, type Product } from "./binding";
import {
  POLYMERASES,
  primingProbability,
  simulateAmplification,
  type AmpliconSpec,
  type KineticsResult,
  type Protocol,
} from "./kinetics";
import { copiesFromMass, parseSequence } from "./sequence";
import { freeMg, nnParams, type SaltConditions } from "./thermo/nn";
import { dimer, hairpin } from "./thermo/structure";

export interface SimulationInput {
  template: string;
  forward: string;
  reverse: string;
  circular: boolean;
  templateAmount: number;
  templateUnit: "ng" | "copies";
  /** Size of the template molecule for ng → copies (defaults to the pasted length) */
  moleculeLengthBp?: number;
  protocol: Protocol;
  volumeUl: number;
  primerUm: number;
  dntpUm: number;
  mgMm: number;
  monovalentMm: number;
  polymeraseId: string;
  units: number;
  maxMismatches?: number;
  /** DMSO, % (v/v) */
  dmsoPct?: number;
}

export const DEFAULT_PROTOCOL: Protocol = {
  initialDenatureS: 120,
  denatureC: 95,
  denatureS: 30,
  annealC: 58,
  annealS: 30,
  extendC: 72,
  extendS: 30,
  cycles: 30,
};

export interface ProductRow {
  id: string;
  kind: AmpliconSpec["kind"];
  length: number;
  label: string;
  detail: string;
  copies: number;
  massNg: number;
  concNgUl: number;
  sequence?: string;
  product?: Product;
}

export interface SimulationResult {
  errors: string[];
  warnings: Warning[];
  template?: { seq: string; name?: string };
  primers?: [PrimerReport, PrimerReport];
  pair?: PairReport;
  products: ProductRow[];
  kinetics?: KineticsResult;
  templateCopies?: number;
  salt?: SaltConditions;
}

const MAX_KINETIC_PRODUCTS = 40;
const PRIMER_NAMES = ["F", "R"];

export function simulate(input: SimulationInput): SimulationResult {
  const errors: string[] = [];
  const warnings: Warning[] = [];

  const t = parseSequence(input.template, { allowAmbiguous: true });
  const f = parseSequence(input.forward);
  const r = parseSequence(input.reverse);
  t.errors.forEach((e) => errors.push(`Template: ${e}`));
  f.errors.forEach((e) => errors.push(`Forward primer: ${e}`));
  r.errors.forEach((e) => errors.push(`Reverse primer: ${e}`));
  if (!t.seq) errors.push("Template is empty.");
  if (f.seq.length < 10) errors.push("Forward primer needs at least 10 nt.");
  if (r.seq.length < 10) errors.push("Reverse primer needs at least 10 nt.");
  if (t.seq.length > 2_000_000)
    errors.push("Template is longer than 2 Mb; paste the region of interest.");
  t.warnings.forEach((w) =>
    warnings.push({ level: "info", text: `Template: ${w}` }),
  );
  if (errors.length) return { errors, warnings, products: [] };

  const pol =
    POLYMERASES.find((p) => p.id === input.polymeraseId) ?? POLYMERASES[0]!;
  const salt: SaltConditions = {
    monovalentMm: input.monovalentMm,
    mgMm: input.mgMm,
    dntpMm: (4 * input.dntpUm) / 1000,
    oligoNm: input.primerUm * 1000,
    method: "owczarzy2008",
    dmsoPct: input.dmsoPct ?? 0,
  };
  const primers = [f.seq, r.seq];

  // ---- Primer report ----------------------------------------------------------
  const fr = analyzePrimer(f.seq, salt, "Forward primer");
  const rr = analyzePrimer(r.seq, salt, "Reverse primer");
  const pair = analyzePair(fr, rr, salt);

  const p = input.protocol;
  const minTm = Math.min(fr.tm, rr.tm);
  const dTa = p.annealC - minTm;
  // How the annealing temperature affects priming, from the kinetic model
  const primed = Math.min(
    ...[f.seq, r.seq].map((s) =>
      primingProbability(
        nnParams(s),
        p.annealC,
        salt,
        input.primerUm * 1e-6,
        p.annealS,
      ),
    ),
  );
  const pct = `${Math.round(primed * 100)} %`;
  const above = `Annealing at ${p.annealC} °C is ${dTa.toFixed(1)} °C above the lower primer Tm (${minTm.toFixed(1)} °C)`;
  if (primed < 0.3)
    warnings.push({
      level: "error",
      text: `${above}: little or no product expected (only ~${pct} of sites primed per cycle).`,
    });
  else if (primed < 0.85)
    warnings.push({
      level: "warn",
      text: `${above}: low yield expected (~${pct} of sites primed per cycle).`,
    });
  else if (dTa > 2)
    warnings.push({
      level: "info",
      text: `${above}. Primers still bind long enough to be extended (~${pct} per cycle), but there is little margin.`,
    });
  else if (dTa < -10)
    warnings.push({
      level: "info",
      text: `Annealing at ${p.annealC} °C is ${(-dTa).toFixed(1)} °C below the lower primer Tm: partly matching sites can be primed. Check the product table for off-target products.`,
    });

  // ---- Binding sites and products --------------------------------------------
  const sites = findBindingSites(t.seq, primers, salt, {
    maxMismatches: input.maxMismatches ?? 3,
    circular: input.circular,
  });
  const products = predictProducts(t.seq, primers, sites, {
    circular: input.circular,
  });
  const kept = products.slice(0, MAX_KINETIC_PRODUCTS);
  if (products.length > kept.length)
    warnings.push({
      level: "info",
      text: `${products.length} possible products; only the ${kept.length} most likely are simulated.`,
    });

  const amplicons: AmpliconSpec[] = kept.map((pr) => ({
    id: pr.id,
    kind: pr.kind,
    length: pr.length,
    primerA: pr.fwd.primer,
    primerB: pr.rev.primer,
    siteA: pr.fwd.params
      ? {
          primer: pr.fwd.primer,
          params: pr.fwd.params,
          extensionFactor: pr.fwd.extensionFactor,
        }
      : null,
    siteB: pr.rev.params
      ? {
          primer: pr.rev.primer,
          params: pr.rev.params,
          extensionFactor: pr.rev.extensionFactor,
        }
      : null,
  }));

  // Primer dimers from 3'-overlapping primer pairs (F·F, R·R, F·R)
  const dimerRows: { spec: AmpliconSpec; detail: string }[] = [];
  for (const [i, j] of [
    [0, 1],
    [0, 0],
    [1, 1],
  ] as const) {
    const d = dimer(primers[i]!, primers[j]!, salt).threePrime;
    if (!d || d.pairs < 3) continue;
    const length = primers[i]!.length + primers[j]!.length - d.pairs;
    const id = `dimer-${PRIMER_NAMES[i]}${PRIMER_NAMES[j]}`;
    dimerRows.push({
      spec: {
        id,
        kind: "primer-dimer",
        length,
        primerA: i,
        primerB: j,
        siteA: null,
        siteB: null,
        dimer: d.params,
      },
      detail: `${PRIMER_NAMES[i]}·${PRIMER_NAMES[j]} overlap of ${d.pairs} bp at the 3' end (ΔG37 ${d.dG.toFixed(1)} kcal/mol)`,
    });
    amplicons.push(dimerRows.at(-1)!.spec);
  }

  // ---- Template copies --------------------------------------------------------
  const molLen =
    input.moleculeLengthBp && input.moleculeLengthBp > 0
      ? input.moleculeLengthBp
      : t.seq.length;
  const templateCopies =
    input.templateUnit === "copies"
      ? input.templateAmount
      : copiesFromMass(input.templateAmount, molLen);

  const kinetics = simulateAmplification({
    primers: primers.map((s) => {
      const hp = hairpin(s, salt, p.annealC);
      const RT = (1.987 * (p.annealC + 273.15)) / 1000;
      return {
        seq: s,
        params: nnParams(s),
        unfolded: hp ? 1 / (1 + Math.exp(-hp.dG / RT)) : 1,
      };
    }),
    amplicons,
    templateCopies,
    templateLength: molLen,
    reaction: {
      volumeUl: input.volumeUl,
      primerUm: input.primerUm,
      dntpUm: input.dntpUm,
      mgMm: input.mgMm,
      monovalentMm: input.monovalentMm,
      units: input.units,
      polymerase: pol,
      hotStart: pol.hotStart,
    },
    protocol: p,
    salt,
  });

  // ---- Product table ----------------------------------------------------------
  const rows: ProductRow[] = amplicons.map((a, k) => {
    const res = kinetics.amplicons[k]!;
    const pr = k < kept.length ? kept[k] : undefined;
    let label: string;
    let detail: string;
    if (pr) {
      const name = (i: number) => PRIMER_NAMES[i]!;
      label = `${name(pr.fwd.primer)} → ${name(pr.rev.primer)}`;
      const mm = (s: typeof pr.fwd) =>
        s.mismatches === 0
          ? "exact"
          : `${s.mismatches} mismatch${s.mismatches > 1 ? "es" : ""} (${s.mismatchFrom3.map((d) => (d === 0 ? "3' end" : `${d} from 3'`)).join(", ")})`;
      detail = `${pr.start + 1}–${pr.end} · ${name(pr.fwd.primer)} ${mm(pr.fwd)}, ${name(pr.rev.primer)} ${mm(pr.rev)}`;
    } else {
      const d = dimerRows.find((x) => x.spec.id === a.id)!;
      label = "primer dimer";
      detail = d.detail;
    }
    return {
      id: a.id,
      kind: a.kind,
      length: a.length,
      label,
      detail,
      copies: res.copies,
      massNg: res.massNg,
      concNgUl: res.massNg / input.volumeUl,
      sequence: pr?.sequence,
      product: pr,
    };
  });

  // ---- Outcome warnings ------------------------------------------------------
  const target = rows.find((x) => x.kind === "target");
  const fSites = sites.filter(
    (s) => s.primer === 0 && s.mismatches === 0,
  ).length;
  const rSites = sites.filter(
    (s) => s.primer === 1 && s.mismatches === 0,
  ).length;
  if (!target) {
    const why =
      fSites === 0 || rSites === 0
        ? `${fSites === 0 ? "the forward" : "the reverse"} primer has no exact binding site on the template`
        : "the exact sites do not face each other within 15 kb";
    warnings.push({ level: "error", text: `No intended product: ${why}.` });
  } else {
    const k = rows.indexOf(target);
    const fExt = kinetics.amplicons[k]!.extensionCompletion;
    if (fExt < 0.95) {
      const need = Math.ceil(target.length / (pol.rateNtPerS * 0.6));
      warnings.push({
        level: fExt < 0.5 ? "error" : "warn",
        text: `Extension of ${p.extendS} s is short for the ${target.length} bp product (only ~${Math.round(fExt * 100)} % of strands finish per cycle). Try ≥ ${need} s.`,
      });
    }
    if (target.massNg < 5 && templateCopies > 0)
      warnings.push({
        level: "warn",
        text: `Little target product (${target.massNg.toFixed(1)} ng): it may not be visible on a gel.`,
      });
  }
  const ref = Math.max(target?.massNg ?? 0, 5);
  for (const row of rows) {
    if (row.kind === "off-target" && row.massNg > 0.1 * ref)
      warnings.push({
        level: "warn",
        text: `Off-target product of ${row.length} bp expected (${row.label}; ${row.detail}).`,
      });
    if (row.kind === "primer-dimer" && row.massNg > 2)
      warnings.push({
        level: "warn",
        text: `Primer dimer (~${row.length} bp) expected: ${row.detail}.`,
      });
  }
  if (templateCopies === 0)
    warnings.push({
      level: "info",
      text: "No template (no-template control): only primer-derived products can form.",
    });
  else if (templateCopies < 10)
    warnings.push({
      level: "warn",
      text: `Only ~${templateCopies.toFixed(1)} template copies: results vary strongly between replicates (Poisson sampling); this deterministic model shows the average.`,
    });
  const mgFreeMm = freeMg(input.mgMm / 1000, (4 * input.dntpUm) / 1e6) * 1000;
  if (mgFreeMm < 0.3)
    warnings.push({
      level: "warn",
      text: `Only ~${mgFreeMm.toFixed(2)} mM Mg²⁺ is free after dNTP binding: polymerase activity is reduced.`,
    });
  if (input.mgMm > 4)
    warnings.push({
      level: "info",
      text: `${input.mgMm} mM Mg²⁺ stabilises partly matched primer binding (more off-target product) and lowers fidelity.`,
    });
  const plateau = kinetics.cycles.findIndex(
    (c, k) =>
      k > 3 &&
      c.signal > 0 &&
      c.signal < kinetics.cycles[k - 1]!.signal * 1.1 &&
      c.signal > kinetics.threshold,
  );
  if (plateau > 0 && p.cycles - plateau > 5)
    warnings.push({
      level: "info",
      text: `The reaction plateaus around cycle ${plateau}; the last ${p.cycles - plateau} cycles mostly add background and heteroduplexes.`,
    });

  [...fr.warnings, ...rr.warnings, ...pair.warnings].forEach((w) =>
    warnings.push(w),
  );
  const order = { error: 0, warn: 1, info: 2 };
  warnings.sort((a, b) => order[a.level] - order[b.level]);

  return {
    errors,
    warnings,
    template: { seq: t.seq, name: t.name },
    primers: [fr, rr],
    pair,
    products: rows,
    kinetics,
    templateCopies,
    salt,
  };
}
