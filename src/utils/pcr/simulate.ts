// =============================================================================
// End-to-end simulation: parse inputs → primer report → binding search →
// product prediction → template features → kinetics → fidelity/chimeras →
// plain-language warnings.
// =============================================================================

import {
  analyzePair,
  analyzePrimer,
  type PairReport,
  type PrimerReport,
  type Warning,
} from "./analysis";
import {
  findBindingSites,
  predictProducts,
  type BindingSite,
  type Product,
} from "./binding";
import {
  chimeraFraction,
  differences,
  doublings,
  errorSummary,
} from "./fidelity";
import {
  POLYMERASES,
  REBIND_S,
  RATE_CV,
  competitiveTheta,
  primingProbability,
  rateAt,
  simulateAmplification,
  type AmpliconSpec,
  type KineticsInput,
  type KineticsResult,
  type Polymerase,
  type Protocol,
} from "./kinetics";
import {
  copiesFromMass,
  parseSequence,
  parseTemplates,
  reverseComplement,
} from "./sequence";
import {
  denatureFractionOf,
  domainTm,
  integrityFraction,
  siteAccessibility,
  structurePause,
} from "./template";
import {
  fractionBound,
  freeMg,
  nnParams,
  type SaltConditions,
} from "./thermo/nn";
import { dimer, hairpin } from "./thermo/structure";

export interface SimulationInput {
  /** One or more FASTA records; several records form a template mixture */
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
  /** Mean intact fragment length / lesion spacing of the template, bp (blank = intact) */
  templateFragmentBp?: number;
  /** Polymerase activity left by inhibitors carried over with the sample, 0–1 */
  inhibitorActivity?: number;
  /** Skip the (slower) template-structure scans */
  fast?: boolean;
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

/**
 * Typical two-step qPCR protocol (combined annealing/extension at 60 °C,
 * 40 cycles) in 20 µL with 0.3 µM primers. Mg2+ is left as set: master-mix
 * compositions are proprietary. A starting point, not a vendor protocol.
 */
export const QPCR_PRESET = {
  protocol: {
    initialDenatureS: 120,
    denatureC: 95,
    denatureS: 15,
    annealC: 60,
    annealS: 30,
    extendC: 60,
    extendS: 30,
    cycles: 40,
  } satisfies Protocol,
  volumeUl: 20,
  primerUm: 0.3,
};

export interface ProductFeatures {
  domainTm: number;
  denature: number;
  /** Template-site accessibility for the two primers (seeding) */
  siteAccessA: number;
  siteAccessB: number;
  /** Accessibility of the primer sites at the product ends */
  accessA: number;
  accessB: number;
  pauseA: number;
  pauseB: number;
  worstHairpinDG: number | null;
  siteDG: number | null;
  /** Largest relative loss of primer occupancy caused by template structure */
  siteLoss: number;
  integrity: number;
}

export interface ProductRow {
  id: string;
  kind: AmpliconSpec["kind"];
  length: number;
  label: string;
  detail: string;
  /** Template record this product comes from (mixtures) */
  template?: string;
  copies: number;
  massNg: number;
  concNgUl: number;
  sequence?: string;
  product?: Product;
  features?: ProductFeatures;
  /** Doublings from amplifiable template to final copies */
  doublings?: number;
  mutationsPerMolecule?: number;
  errorFree?: number;
}

export interface ChimeraRow {
  a: string;
  b: string;
  differences: number;
  spanBp: number;
  fraction: number;
}

export interface TemplateSummary {
  name: string;
  length: number;
  fraction: number;
  copies: number;
}

export interface SimulationResult {
  errors: string[];
  warnings: Warning[];
  template?: { seq: string; name?: string };
  templates?: TemplateSummary[];
  primers?: [PrimerReport, PrimerReport];
  pair?: PairReport;
  products: ProductRow[];
  kinetics?: KineticsResult;
  kineticsInput?: KineticsInput;
  templateCopies?: number;
  salt?: SaltConditions;
  polymerase?: Polymerase;
  chimeras?: ChimeraRow[];
}

const MAX_KINETIC_PRODUCTS = 40;
const PRIMER_NAMES = ["F", "R"];

interface TaggedProduct extends Product {
  record: number;
}

export function simulate(input: SimulationInput): SimulationResult {
  const errors: string[] = [];
  const warnings: Warning[] = [];

  const tp = parseTemplates(input.template);
  const f = parseSequence(input.forward);
  const r = parseSequence(input.reverse);
  tp.errors.forEach((e) => errors.push(`Template: ${e}`));
  f.errors.forEach((e) => errors.push(`Forward primer: ${e}`));
  r.errors.forEach((e) => errors.push(`Reverse primer: ${e}`));
  const records = tp.records;
  if (!records.length) errors.push("Template is empty.");
  if (f.seq.length < 10) errors.push("Forward primer needs at least 10 nt.");
  if (r.seq.length < 10) errors.push("Reverse primer needs at least 10 nt.");
  const totalBp = records.reduce((s, x) => s + x.seq.length, 0);
  if (totalBp > 2_000_000)
    errors.push("Template is longer than 2 Mb; paste the region of interest.");
  if (records.length > 8)
    errors.push("At most 8 template records are supported in a mixture.");
  tp.warnings.forEach((w) =>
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
  const p = input.protocol;

  // ---- Primer report ----------------------------------------------------------
  const fr = analyzePrimer(f.seq, salt, "Forward primer");
  const rr = analyzePrimer(r.seq, salt, "Reverse primer");
  const pair = analyzePair(fr, rr, salt);
  annealingWarnings(warnings, fr, rr, f.seq, r.seq, input, salt);

  // ---- Template copies per record ----------------------------------------------
  const templates: TemplateSummary[] = records.map((rec) => {
    const molLen =
      input.moleculeLengthBp && input.moleculeLengthBp > 0
        ? input.moleculeLengthBp
        : rec.seq.length;
    const copies =
      input.templateUnit === "copies"
        ? input.templateAmount * rec.fraction
        : copiesFromMass(input.templateAmount * rec.fraction, molLen);
    return {
      name: records.length > 1 ? rec.name : rec.name,
      length: molLen,
      fraction: rec.fraction,
      copies,
    };
  });
  const templateCopies = templates.reduce((s, x) => s + x.copies, 0);
  const templateBp = templates.reduce((s, x) => s + x.copies * x.length, 0);

  // ---- Binding sites and products --------------------------------------------
  const allSites: BindingSite[][] = [];
  const tagged: TaggedProduct[] = [];
  records.forEach((rec, ri) => {
    const sites = findBindingSites(rec.seq, primers, salt, {
      maxMismatches: input.maxMismatches ?? 3,
      circular: input.circular,
    });
    allSites.push(sites);
    predictProducts(rec.seq, primers, sites, {
      circular: input.circular,
    }).forEach((pr) =>
      tagged.push({ ...pr, id: `t${ri}:${pr.id}`, record: ri }),
    );
  });
  tagged.sort(
    (a, b) =>
      (a.kind === "target" ? 0 : 1) - (b.kind === "target" ? 0 : 1) ||
      a.length - b.length,
  );
  const kept = tagged.slice(0, MAX_KINETIC_PRODUCTS);
  if (tagged.length > kept.length)
    warnings.push({
      level: "info",
      text: `${tagged.length} possible products; only the ${kept.length} most likely are simulated.`,
    });

  const intact = (L: number) => integrityFraction(L, input.templateFragmentBp);
  const amplicons: AmpliconSpec[] = kept.map((pr) => ({
    id: pr.id,
    kind: pr.kind,
    length: pr.length,
    primerA: pr.fwd.primer,
    primerB: pr.rev.primer,
    templateCopies: templates[pr.record]!.copies * intact(pr.length),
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
  const dimerRows: { spec: AmpliconSpec; detail: string; sequence: string }[] =
    [];
  for (const [i, j] of [
    [0, 1],
    [0, 0],
    [1, 1],
  ] as const) {
    const d = dimer(primers[i]!, primers[j]!, salt).threePrime;
    if (!d || d.pairs < 3) continue;
    const spec: AmpliconSpec = {
      id: `dimer-${PRIMER_NAMES[i]}${PRIMER_NAMES[j]}`,
      kind: "primer-dimer",
      length: primers[i]!.length + primers[j]!.length - d.pairs,
      primerA: i,
      primerB: j,
      siteA: null,
      siteB: null,
      dimer: d.params,
    };
    dimerRows.push({
      spec,
      // primer A extended across primer B (overlap counted once)
      sequence: primers[i]! + reverseComplement(primers[j]!).slice(d.pairs),
      detail: `${PRIMER_NAMES[i]}·${PRIMER_NAMES[j]} overlap of ${d.pairs} bp at the 3' end (ΔG37 ${d.dG.toFixed(1)} kcal/mol)`,
    });
    amplicons.push(spec);
  }

  const RT = (1.987 * (p.annealC + 273.15)) / 1000;
  const kinInput: KineticsInput = {
    primers: primers.map((s) => {
      const hp = hairpin(s, salt, p.annealC);
      return {
        seq: s,
        params: nnParams(s),
        unfolded: hp ? 1 / (1 + Math.exp(-hp.dG / RT)) : 1,
      };
    }),
    amplicons,
    templateCopies,
    templateLength: templateCopies > 0 ? templateBp / templateCopies : 0,
    reaction: {
      volumeUl: input.volumeUl,
      primerUm: input.primerUm,
      dntpUm: input.dntpUm,
      mgMm: input.mgMm,
      monovalentMm: input.monovalentMm,
      units: input.units,
      polymerase: pol,
      hotStart: pol.hotStart,
      inhibitorActivity: input.inhibitorActivity ?? 1,
    },
    protocol: p,
    salt,
  };

  // ---- Template features: pass 1 finds the products that matter ---------------
  const features: (ProductFeatures | undefined)[] = [];
  kept.forEach((pr, k) => {
    const a = amplicons[k]!;
    const dTm = domainTm(pr.sequence, salt);
    a.denature = denatureFractionOf(pr.sequence, p.denatureC, salt);
    features[k] = {
      domainTm: dTm,
      denature: a.denature,
      siteAccessA: 1,
      siteAccessB: 1,
      accessA: 1,
      accessB: 1,
      pauseA: 0,
      pauseB: 0,
      worstHairpinDG: null,
      siteDG: null,
      siteLoss: 0,
      integrity: intact(pr.length),
    };
  });
  let kinetics = simulateAmplification(kinInput);

  if (!input.fast) {
    const maxMass = Math.max(1e-12, ...kinetics.amplicons.map((x) => x.massNg));
    const cache = new Map<string, ReturnType<typeof structurePause>>();
    const pause = (strand: string) => {
      if (!cache.has(strand))
        cache.set(
          strand,
          structurePause(strand, p.extendC, salt, rateAt(pol, p.extendC)),
        );
      return cache.get(strand)!;
    };
    kept.forEach((pr, k) => {
      const important =
        pr.kind === "target" ||
        kinetics.amplicons[k]!.massNg > 0.01 * maxMass ||
        k < 3;
      if (!important) return;
      const a = amplicons[k]!;
      const ft = features[k]!;
      const rec = records[pr.record]!.seq;
      const L = rec.length;
      const mA = primers[pr.fwd.primer]!.length;
      const mB = primers[pr.rev.primer]!.length;
      // Template sites: the forward site anneals to the bottom strand
      if (pr.fwd.end <= L) {
        const s = siteAccessibility(
          reverseComplement(rec),
          L - pr.fwd.end,
          L - pr.fwd.start,
          p.annealC,
          salt,
        );
        ft.siteAccessA = s.open;
        if (s.dG != null) ft.siteDG = Math.min(ft.siteDG ?? 0, s.dG);
      }
      if (pr.rev.end <= L) {
        const s = siteAccessibility(
          rec,
          pr.rev.start,
          pr.rev.end,
          p.annealC,
          salt,
        );
        ft.siteAccessB = s.open;
        if (s.dG != null) ft.siteDG = Math.min(ft.siteDG ?? 0, s.dG);
      }
      a.siteA!.access = ft.siteAccessA;
      a.siteB!.access = ft.siteAccessB;
      // How much the competing structure lowers occupancy for the exact primer
      const loss = (primerIdx: number, open: number) => {
        const t0 = fractionBound(
          nnParams(primers[primerIdx]!),
          p.annealC,
          salt,
          input.primerUm * 1e-6,
        );
        return 1 - competitiveTheta(t0, open) / t0;
      };
      // Product strands: A anneals to the 3' end of the bottom strand, B to the top
      const top = pr.sequence;
      const bottom = reverseComplement(top);
      ft.accessA = siteAccessibility(
        bottom,
        bottom.length - mA,
        bottom.length,
        p.annealC,
        salt,
      ).open;
      ft.accessB = siteAccessibility(
        top,
        top.length - mB,
        top.length,
        p.annealC,
        salt,
      ).open;
      a.accessA = ft.accessA;
      a.accessB = ft.accessB;
      ft.siteLoss = Math.max(
        loss(pr.fwd.primer, Math.min(ft.siteAccessA, ft.accessA)),
        loss(pr.rev.primer, Math.min(ft.siteAccessB, ft.accessB)),
      );
      // Extending primer A copies the bottom strand; primer B copies the top
      const pa = pause(bottom);
      const pb = pause(top);
      ft.pauseA = pa.seconds;
      ft.pauseB = pb.seconds;
      a.pauseA = pa.seconds;
      a.pauseB = pb.seconds;
      const worst = [pa.worstDG, pb.worstDG].filter(
        (x): x is number => x != null,
      );
      ft.worstHairpinDG = worst.length ? Math.min(...worst) : null;
    });
    kinetics = simulateAmplification(kinInput);
  }

  // ---- Product table ----------------------------------------------------------
  const name = (i: number) => PRIMER_NAMES[i]!;
  const rows: ProductRow[] = amplicons.map((a, k) => {
    const res = kinetics.amplicons[k]!;
    const pr = k < kept.length ? kept[k] : undefined;
    let label: string;
    let detail: string;
    let row: Partial<ProductRow> = {};
    if (pr) {
      label = `${name(pr.fwd.primer)} → ${name(pr.rev.primer)}`;
      const mm = (s: typeof pr.fwd) =>
        s.mismatches === 0
          ? "exact"
          : `${s.mismatches} mismatch${s.mismatches > 1 ? "es" : ""} (${s.mismatchFrom3.map((d) => (d === 0 ? "3' end" : `${d} from 3'`)).join(", ")})`;
      detail = `${pr.start + 1}–${pr.end} · ${name(pr.fwd.primer)} ${mm(pr.fwd)}, ${name(pr.rev.primer)} ${mm(pr.rev)}`;
      const n = doublings(res.copies, a.templateCopies ?? 0);
      const e = errorSummary(pr.length, n, pol.errorRate);
      row = {
        template: records.length > 1 ? records[pr.record]!.name : undefined,
        features: features[k],
        doublings: n,
        mutationsPerMolecule: e.mutationsPerMolecule,
        errorFree: e.errorFree,
      };
    } else {
      label = "primer dimer";
      detail = dimerRows.find((x) => x.spec.id === a.id)!.detail;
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
      sequence:
        pr?.sequence ?? dimerRows.find((x) => x.spec.id === a.id)?.sequence,
      product: pr,
      ...row,
    };
  });

  // ---- Chimeras between related templates -------------------------------------
  const chimeras: ChimeraRow[] = [];
  const targets = rows.filter((x) => x.kind === "target" && x.sequence);
  for (let i = 0; i < targets.length; i++) {
    for (let j = i + 1; j < targets.length; j++) {
      const A = targets[i]!;
      const B = targets[j]!;
      if (A.template === B.template || A.length !== B.length) continue;
      const diff = differences(A.sequence!, B.sequence!);
      if (diff.length < 2) continue;
      const span = diff.at(-1)! - diff[0]!;
      const n = Math.max(A.doublings ?? 0, B.doublings ?? 0);
      chimeras.push({
        a: A.template ?? "A",
        b: B.template ?? "B",
        differences: diff.length,
        spanBp: span,
        fraction: chimeraFraction(
          span,
          n,
          pol.recombinationRate,
          A.copies / (A.copies + B.copies),
        ),
      });
    }
  }
  if (
    records.length > 1 &&
    targets.length > 1 &&
    new Set(targets.map((t) => t.length)).size > 1
  )
    warnings.push({
      level: "info",
      text: "Chimeras are estimated only between targets of equal length (no alignment with indels).",
    });

  outcomeWarnings(
    warnings,
    rows,
    kinetics,
    allSites,
    input,
    pol,
    templateCopies,
    chimeras,
  );
  [...fr.warnings, ...rr.warnings, ...pair.warnings].forEach((w) =>
    warnings.push(w),
  );
  const order = { error: 0, warn: 1, info: 2 };
  warnings.sort((a, b) => order[a.level] - order[b.level]);

  return {
    errors,
    warnings,
    template: { seq: records[0]!.seq, name: records[0]!.name },
    templates,
    primers: [fr, rr],
    pair,
    products: rows,
    kinetics,
    kineticsInput: kinInput,
    templateCopies,
    salt,
    polymerase: pol,
    chimeras,
  };
}

function annealingWarnings(
  warnings: Warning[],
  fr: PrimerReport,
  rr: PrimerReport,
  fSeq: string,
  rSeq: string,
  input: SimulationInput,
  salt: SaltConditions,
) {
  const p = input.protocol;
  const minTm = Math.min(fr.tm, rr.tm);
  const dTa = p.annealC - minTm;
  // How the annealing temperature affects priming, from the kinetic model
  const primed = Math.min(
    ...[fSeq, rSeq].map((s) =>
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
}

function outcomeWarnings(
  warnings: Warning[],
  rows: ProductRow[],
  kinetics: KineticsResult,
  allSites: BindingSite[][],
  input: SimulationInput,
  pol: Polymerase,
  templateCopies: number,
  chimeras: ChimeraRow[],
) {
  const p = input.protocol;
  const target = rows.find((x) => x.kind === "target");
  const exact = (pi: number) =>
    allSites.some((sites) =>
      sites.some((s) => s.primer === pi && s.mismatches === 0),
    );
  if (!target) {
    const why =
      !exact(0) || !exact(1)
        ? `${!exact(0) ? "the forward" : "the reverse"} primer has no exact binding site on the template`
        : "the exact sites do not face each other within 15 kb";
    warnings.push({ level: "error", text: `No intended product: ${why}.` });
  } else {
    const k = rows.indexOf(target);
    const ft = target.features;
    const fExt = kinetics.amplicons[k]!.extensionCompletion;
    const stall = Math.max(ft?.pauseA ?? 0, ft?.pauseB ?? 0);
    if (fExt < 0.95 && stall > p.extendS) {
      warnings.push({
        level: "error",
        text: `Template secondary structure blocks extension of the ${target.length} bp product${ft?.worstHairpinDG != null ? ` (hairpin ΔG ${ft.worstHairpinDG.toFixed(1)} kcal/mol at ${p.extendC} °C)` : ""}. Longer extension will not fix this; DMSO, a higher extension temperature or primers that avoid the structure can.`,
      });
    } else if (fExt < 0.95) {
      // time for 95 % completion: available ≥ L / (v·(1 − 1.645·CV)) plus overheads
      const pause = Math.max(ft?.pauseA ?? 0, ft?.pauseB ?? 0);
      const need = Math.ceil(
        target.length /
          (rateAt(pol, p.extendC) *
            (input.inhibitorActivity ?? 1) *
            (1 - 1.645 * RATE_CV)) +
          (target.length / pol.processivityNt) * REBIND_S +
          pause,
      );
      warnings.push({
        level: fExt < 0.5 ? "error" : "warn",
        text: `Extension of ${p.extendS} s is short for the ${target.length} bp product with ${pol.label} (only ~${Math.round(fExt * 100)} % of strands finish per cycle). Try ≥ ${need} s.`,
      });
    }
    if (ft) {
      if (ft.denature < 0.9)
        warnings.push({
          level: ft.denature < 0.3 ? "error" : "warn",
          text: `The target has a GC-rich domain (Tm ≈ ${ft.domainTm.toFixed(1)} °C): at ${p.denatureC} °C only ~${Math.round(ft.denature * 100)} % of product melts per cycle. Raise the denaturation temperature or add DMSO.`,
        });
      if (ft.siteLoss > 0.2)
        warnings.push({
          level: ft.siteLoss > 0.6 ? "error" : "warn",
          text: `Template secondary structure competes with a primer for its site at ${p.annealC} °C${ft.siteDG != null ? ` (ΔG ${ft.siteDG.toFixed(1)} kcal/mol)` : ""}: priming there drops by ~${Math.round(ft.siteLoss * 100)} %.`,
        });
      const pause = Math.max(ft.pauseA, ft.pauseB);
      if (
        pause > 0.2 * p.extendS &&
        pause <= p.extendS &&
        ft.worstHairpinDG != null
      )
        warnings.push({
          level: pause > p.extendS ? "error" : "warn",
          text: `Secondary structure inside the amplicon (strongest hairpin ΔG ${ft.worstHairpinDG.toFixed(1)} kcal/mol at ${p.extendC} °C) stalls the polymerase for ~${pause < 10 ? pause.toFixed(1) : Math.round(pause)} s per strand.`,
        });
      if (ft.integrity < 0.5)
        warnings.push({
          level: ft.integrity < 0.1 ? "error" : "warn",
          text: `Template fragmentation: only ~${(ft.integrity * 100).toPrecision(2)} % of template molecules are intact over the ${target.length} bp amplicon. Shorter amplicons work better on degraded DNA.`,
        });
    }
    if (target.massNg < 5 && templateCopies > 0)
      warnings.push({
        level: "warn",
        text: `Little target product (${target.massNg.toFixed(1)} ng): it may not be visible on a gel.`,
      });
    if (target.errorFree != null && target.doublings)
      warnings.push({
        level: target.errorFree < 0.5 ? "warn" : "info",
        text: `${pol.label}: ~${Math.round((1 - target.errorFree) * 100)} % of target molecules carry at least one polymerase error after ~${target.doublings.toFixed(0)} doublings (${target.mutationsPerMolecule!.toFixed(2)} per molecule on average).${target.errorFree < 0.5 ? " Use a proofreading enzyme for cloning." : ""}`,
      });
  }
  const ref = Math.max(target?.massNg ?? 0, 5);
  for (const row of rows) {
    if (row.kind === "off-target" && row.massNg > 0.1 * ref)
      warnings.push({
        level: "warn",
        text: `Off-target product of ${row.length} bp expected (${row.label}${row.template ? `, ${row.template}` : ""}; ${row.detail}).`,
      });
    if (row.kind === "primer-dimer" && row.massNg > 2)
      warnings.push({
        level: "warn",
        text: `Primer dimer (~${row.length} bp) expected: ${row.detail}.`,
      });
  }
  for (const c of chimeras)
    if (c.fraction > 0.01)
      warnings.push({
        level: c.fraction > 0.05 ? "warn" : "info",
        text: `~${(c.fraction * 100).toPrecision(2)} % of ${c.a}/${c.b} products are expected to be chimeras (templates differ at ${c.differences} positions over ${c.spanBp} bp). Fewer cycles and longer extension reduce recombination.`,
      });
  if (templateCopies === 0)
    warnings.push({
      level: "info",
      text: "No template (no-template control): only primer-derived products can form.",
    });
  else if (templateCopies < 20)
    warnings.push({
      level: "warn",
      text: `Only ~${templateCopies.toFixed(1)} template copies: replicates vary strongly (Poisson sampling). Turn on Monte Carlo replicates to see the spread.`,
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
  const inh = input.inhibitorActivity ?? 1;
  if (inh < 1)
    warnings.push({
      level: inh < 0.3 ? "warn" : "info",
      text: `Inhibitors leave ~${Math.round(inh * 100)} % polymerase activity: lower efficiency and a later Ct. Diluting the template dilutes the inhibitor too.`,
    });
  const last = kinetics.cycles.at(-1)!;
  const first = kinetics.cycles[0]!;
  if (first.mgFreeMm > 0 && last.mgFreeMm < 0.8 * first.mgFreeMm)
    warnings.push({
      level: "info",
      text: `Pyrophosphate released during synthesis (~${Math.round(last.ppiUm)} µM) lowers free Mg²⁺ from ${first.mgFreeMm.toFixed(2)} to ${last.mgFreeMm.toFixed(2)} mM by the last cycle.`,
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
      text: `The reaction plateaus around cycle ${plateau}; the last ${p.cycles - plateau} cycles mostly add background, heteroduplexes and chimeras.`,
    });
}
