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
  mismatchExtensionFactor,
} from "./binding";
import {
  chimeraFraction,
  differences,
  doublings,
  errorSummary,
} from "./fidelity";
import {
  POLYMERASES,
  extensionTimeFor,
  extensionCompletion,
  enzymeAvailability,
  mgActivity,
  THRESHOLD_NG_UL,
  DNTP_KM_UM,
  rampCredit,
  competitiveTheta,
  primingProbability,
  annealAt,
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
  copiesFromRnaMass,
  parseSequence,
  parseTemplates,
  reverseComplement,
} from "./sequence";
import {
  denatureFractionOf,
  denatureLogK,
  domainTm,
  integrityFraction,
  siteAccessibility,
  structurePause,
} from "./template";
import {
  fractionBound,
  freeMg,
  nnParams,
  primerTm,
  DMSO_TM_PER_PCT,
  type SaltConditions,
} from "./thermo/nn";
import { extendableDimer, hairpin } from "./thermo/structure";

export interface PrimerPairInput {
  name?: string;
  forward: string;
  reverse: string;
  /** Concentration of each primer of this pair, µM (defaults to primerUm) */
  primerUm?: number;
}

/**
 * Reverse transcription before PCR (RT-PCR). RT yield depends on the gene,
 * the priming strategy and the enzyme and cannot be predicted from sequence
 * (Ståhlberg et al. 2004 Clin Chem 50:509), so the efficiency is an input.
 * The model adds how much of the cDNA covers the amplicon:
 *   gene-specific  primed at the reverse-primer site: e^(−L/λ) for the
 *                  amplicon length L
 *   oligo(dT)      primed at the poly(A) tail: e^(−d/λ), d = distance from the
 *                  3' end of the RNA to the far end of the amplicon
 *   random         random hexamers: cDNA fragments of mean length F cover
 *                  the amplicon with probability e^(−L/F)
 * λ = 2000 nt and F = 800 nt are ASSUMED typical values. First-strand cDNA
 * is single-stranded, so in the first cycle only the forward primer can
 * prime it.
 */
export interface RtOptions {
  priming: "gene-specific" | "oligo-dT" | "random";
  /** Fraction of RNA molecules reverse transcribed (0–1) */
  efficiency: number;
  /**
   * Target transcripts per ng of total RNA, used when the amount is given in
   * ng. Without it the RNA mass is treated as pure transcript (an in-vitro
   * transcript), and a warning says so. ~10⁴/ng is a moderate mRNA (about
   * 100 copies per cell at ~10 pg total RNA per cell).
   */
  copiesPerNg?: number;
}
export const RT_LENGTH_NT = 2000; // ASSUMED
/** Least band mass (ng) usually visible on a stained agarose gel */
export const GEL_VISIBLE_NG = 5;
/** Extension of a 3'-mismatched primer by a proofreading enzyme, relative (ASSUMED) */
export const PROOFREAD_3P_FACTOR = 0.5;
/**
 * 3'-overlap dimers less stable than this (kcal/mol, 37 °C) are not seeded.
 * The primer report flags dimers below −5; between −3 and −5 they only
 * matter when template is scarce, which the kinetics decide.
 */
export const DIMER_SEED_MAX_DG = -3;
export const RANDOM_CDNA_NT = 800; // ASSUMED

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
  /**
   * Real-time run: a target that never reaches the detection threshold (no
   * Cq) counts as a poor outcome even when it would be visible on a gel
   */
  realTime?: boolean;
  /** Hot-start formulation; defaults to the enzyme preset */
  hotStart?: boolean;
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
  /** Additional primer pairs (multiplex PCR) */
  extraPairs?: PrimerPairInput[];
  /** Template is RNA: reverse-transcribe first (RT-PCR) */
  rt?: RtOptions | null;
}

/**
 * Appended where a response's size rests on one assumed constant (the Morris
 * screen, scripts/analysis/sensitivity.ts): the direction is modelled, the
 * magnitude is indicative.
 */
export const INDICATIVE =
  " The size of this effect rests on an assumed constant (see How it works, sensitivity): read the direction, not the number.";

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
  /** Primers that make it (indices into the primer list) */
  primers?: [number, number];
  label: string;
  detail: string;
  /** Template record this product comes from (mixtures) */
  template?: string;
  /** Intended primer pair (multiplex), for targets */
  pair?: number;
  pairName?: string;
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
  primers?: PrimerReport[];
  /** Report for the first primer pair (and all pairs in `pairs`) */
  pair?: PairReport;
  pairs?: { name: string; primers: [number, number]; report: PairReport }[];
  /** Names of every primer, in order (F, R, F2, R2, …) */
  primerNames?: string[];
  /** Fraction of RNA converted to cDNA covering each target (RT-PCR) */
  rtCoverage?: { pair: string; coverage: number }[];
  products: ProductRow[];
  kinetics?: KineticsResult;
  kineticsInput?: KineticsInput;
  templateCopies?: number;
  salt?: SaltConditions;
  polymerase?: Polymerase;
  chimeras?: ChimeraRow[];
}

const MAX_KINETIC_PRODUCTS = 40;

interface TaggedProduct extends Product {
  record: number;
}

export function simulate(input: SimulationInput): SimulationResult {
  const errors: string[] = [];
  const warnings: Warning[] = [];

  const tp = parseTemplates(input.template);
  tp.errors.forEach((e) => errors.push(`Template: ${e}`));
  const records = tp.records;
  if (!records.length) errors.push("Template is empty.");
  // Primer pairs: the main pair plus any multiplex pairs
  const pairInputs: PrimerPairInput[] = [
    { name: "Pair 1", forward: input.forward, reverse: input.reverse },
    ...(input.extraPairs ?? []).map((x, i) => ({
      ...x,
      name: x.name?.trim() || `Pair ${i + 2}`,
    })),
  ];
  const multiplex = pairInputs.length > 1;
  const primers: string[] = [];
  const primerNames: string[] = [];
  const intendedPairs: [number, number][] = [];
  pairInputs.forEach((pi, k) => {
    const label = multiplex ? `${pi.name}: ` : "";
    const f = parseSequence(pi.forward);
    const r = parseSequence(pi.reverse);
    f.errors.forEach((e) => errors.push(`${label}Forward primer: ${e}`));
    r.errors.forEach((e) => errors.push(`${label}Reverse primer: ${e}`));
    if (f.seq.length < 10)
      errors.push(`${label}Forward primer needs at least 10 nt.`);
    if (r.seq.length < 10)
      errors.push(`${label}Reverse primer needs at least 10 nt.`);
    intendedPairs.push([primers.length, primers.length + 1]);
    primers.push(f.seq, r.seq);
    primerNames.push(k === 0 ? "F" : `F${k + 1}`, k === 0 ? "R" : `R${k + 1}`);
  });
  if (pairInputs.length > 6)
    errors.push("At most 6 primer pairs are supported.");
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
  const p = input.protocol;
  const pairName = (k: number) => pairInputs[k]!.name!;

  // ---- Primer report ----------------------------------------------------------
  const reports = primers.map((seq, i) => {
    const k = Math.floor(i / 2);
    const role = i % 2 === 0 ? "Forward primer" : "Reverse primer";
    return analyzePrimer(
      seq,
      salt,
      multiplex ? `${pairName(k)} ${role.toLowerCase()}` : role,
    );
  });
  // ---- Template copies per record ----------------------------------------------
  const templates: TemplateSummary[] = records.map((rec) => {
    const molLen =
      input.moleculeLengthBp && input.moleculeLengthBp > 0
        ? input.moleculeLengthBp
        : rec.seq.length;
    const copies =
      input.templateUnit === "copies"
        ? input.templateAmount * rec.fraction
        : input.rt
          ? input.rt.copiesPerNg && input.rt.copiesPerNg > 0
            ? input.templateAmount * rec.fraction * input.rt.copiesPerNg
            : copiesFromRnaMass(input.templateAmount * rec.fraction, molLen)
          : copiesFromMass(input.templateAmount * rec.fraction, molLen);
    return {
      name: records.length > 1 ? rec.name : rec.name,
      length: molLen,
      fraction: rec.fraction,
      copies,
    };
  });
  const templateCopies = templates.reduce((s, x) => s + x.copies, 0);
  if (input.rt && input.templateUnit === "ng" && !(input.rt.copiesPerNg! > 0))
    warnings.push({
      level: "warn",
      text: `RT-PCR: ${input.templateAmount} ng is treated as pure target transcript (${templates.reduce((s, x) => s + x.copies, 0).toExponential(1)} copies). For total RNA, set the transcript abundance (copies per ng); a moderate mRNA is ~10⁴ per ng.`,
    });
  const templateBp = templates.reduce((s, x) => s + x.copies * x.length, 0);

  // ---- Binding sites and products --------------------------------------------
  const allSites: BindingSite[][] = [];
  const tagged: TaggedProduct[] = [];
  records.forEach((rec, ri) => {
    const sites = findBindingSites(rec.seq, primers, salt, {
      maxMismatches: input.maxMismatches ?? 3,
      circular: input.circular,
    });
    // Proofreading enzymes excise a mismatched 3' terminal base and then
    // extend, so 3'-mismatch discrimination is largely lost (ASSUMED factor)
    if (pol.proofreading)
      for (const st of sites)
        st.extensionFactor = st.mismatchFrom3.reduce(
          (f, d) =>
            f * (d <= 1 ? PROOFREAD_3P_FACTOR : mismatchExtensionFactor(d)),
          1,
        );
    allSites.push(sites);
    predictProducts(rec.seq, primers, sites, {
      circular: input.circular,
      intendedPairs,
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

  // 5' tails: only the anchored 3' segment pairs with the original template,
  // so the first cycles prime at that segment's Tm; once the tail has been
  // copied into products the full primer binds
  intendedPairs.forEach((_, k) => {
    const t = kept.find((x) => x.kind === "target" && x.pair === k);
    if (!t) return;
    for (const site of [t.fwd, t.rev]) {
      if (!site.tail || !site.params) continue;
      const full = primers[site.primer]!;
      // the product can start in any cycle: judge priming at the lowest
      // annealing temperature the program reaches (the final touchdown step)
      const tLow = p.annealC;
      const primed = primingProbability(
        site.params,
        tLow,
        salt,
        input.primerUm * 1e-6,
        p.annealS,
      );
      // same Tm method as the primer report and the touchdown note
      const anchoredTm = primerTm(full.slice(site.tail), salt);
      const base = `${primerNames[site.primer]} has a ${site.tail}-nt 5' tail: only its 3' ${full.length - site.tail} nt pair with the template (Tm ${anchoredTm.toFixed(1)} °C vs ${reports[site.primer]!.tm.toFixed(1)} °C for the full primer on product)`;
      const pct = `~${Math.round(primed * 100)} %`;
      const tag = {
        topic: "tail" as const,
        pair: k,
        loss: 1 - primed,
        early: true,
      };
      warnings.push(
        primed < 0.01
          ? {
              ...tag,
              level: "error",
              text: `${base}. At ${tLow} °C only ${pct} of template sites are primed per cycle, so the product starts late or not at all. A step-up programme helps: a few cycles near the anchored Tm, then the higher temperature.`,
            }
          : primed < 0.1
            ? {
                ...tag,
                level: "warn",
                text: `${base}. At ${tLow} °C only ${pct} of template sites are primed per cycle, so the product starts a few cycles late; a few cycles at a lower annealing temperature first would help.`,
              }
            : {
                ...tag,
                level: "info",
                text: `${base}. The first cycles prime at the lower Tm (${pct} per cycle at ${tLow} °C), after which the copied tail lets the full primer bind more strongly.`,
              },
      );
    }
  });

  // Template-binding part of each primer: the whole primer, or the 3'
  // segment that pairs with the template when the intended target shows a
  // 5' tail. Tm-based design warnings use this part.
  const bindingSeq = primers.map((seq) => seq);
  for (const t of kept)
    if (t.kind === "target")
      for (const st of [t.fwd, t.rev])
        if (st.tail) bindingSeq[st.primer] = primers[st.primer]!.slice(st.tail);
  const bindingReports = bindingSeq.map((seq, i) =>
    seq === primers[i] ? reports[i]! : analyzePrimer(seq, salt),
  );
  bindingReports.forEach((b, i) => {
    if (b !== reports[i]) reports[i]!.bindingTm = b.tm;
  });
  const pairs = intendedPairs.map(([a, b], k) => ({
    name: pairName(k),
    primers: [a, b] as [number, number],
    report: analyzePair(reports[a]!, reports[b]!, salt, [
      bindingReports[a]!.tm,
      bindingReports[b]!.tm,
    ]),
  }));
  // "Too high" uses the full primers: after the first cycles the tails are
  // copied in and the whole primer binds (the tail note covers the early
  // cycles). "Too low / permissive" uses the template-binding parts, which
  // decide mispriming on the template.
  intendedPairs.forEach(([a, b], k) =>
    annealingWarnings(
      warnings,
      reports[a]!,
      reports[b]!,
      primers[a]!,
      primers[b]!,
      Math.min(bindingReports[a]!.tm, bindingReports[b]!.tm),
      input,
      salt,
      multiplex ? pairName(k) : "",
      k,
    ),
  );
  if (multiplex) {
    const tms = bindingReports.map((x) => x.tm);
    const spread = Math.max(...tms) - Math.min(...tms);
    // skip when a single pair's own Tm-difference note already says it
    const pairDiff = Math.max(...pairs.map((x) => x.report.tmDifference));
    if (spread > 5 && spread > pairDiff + 1)
      warnings.push({
        level: "warn",
        text: `Primer Tm values (template-binding parts) across the multiplex span ${spread.toFixed(1)} °C; one annealing temperature cannot suit all pairs, so yields will be unequal.`,
      });
  }

  const intact = (L: number) => integrityFraction(L, input.templateFragmentBp);
  const reversePrimers = new Set(intendedPairs.map(([, b]) => b));
  // Fraction of RNA molecules that become cDNA covering this product
  const rtCover = (pr: TaggedProduct) => {
    const rt = input.rt;
    if (!rt) return 1;
    const eff = Math.min(1, Math.max(0, rt.efficiency));
    const L = pr.length;
    if (rt.priming === "random") return eff * Math.exp(-L / RANDOM_CDNA_NT);
    if (rt.priming === "oligo-dT") {
      const rnaLen = records[pr.record]!.seq.length;
      return eff * Math.exp(-Math.max(0, rnaLen - pr.fwd.start) / RT_LENGTH_NT);
    }
    // gene-specific: cDNA starts at a reverse-primer site
    return reversePrimers.has(pr.rev.primer)
      ? eff * Math.exp(-L / RT_LENGTH_NT)
      : 0;
  };
  const amplicons: AmpliconSpec[] = kept.map((pr) => ({
    id: pr.id,
    kind: pr.kind,
    length: pr.length,
    primerA: pr.fwd.primer,
    primerB: pr.rev.primer,
    templateCopies:
      templates[pr.record]!.copies * intact(pr.length) * rtCover(pr),
    seedOnly: input.rt ? ("A" as const) : undefined,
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

  // Primer dimers from every 3'-overlapping primer combination
  const dimerRows: { spec: AmpliconSpec; detail: string; sequence: string }[] =
    [];
  const combos: [number, number][] = [];
  for (let i = 0; i < primers.length; i++)
    for (let j = i; j < primers.length; j++) combos.push([i, j]);
  for (const [i, j] of combos) {
    const d = extendableDimer(primers[i]!, primers[j]!, salt);
    // a continuous 3'-terminal run weaker than DIMER_SEED_MAX_DG is too
    // transient to seed
    if (!d || d.run < 3 || d.dG > DIMER_SEED_MAX_DG) continue;
    const [ext, other] = d.extended === 0 ? [i, j] : [j, i];
    const spec: AmpliconSpec = {
      id: `dimer-${primerNames[i]}${primerNames[j]}`,
      kind: "primer-dimer",
      length: d.sequence.length,
      primerA: ext,
      primerB: other,
      siteA: null,
      siteB: null,
      dimer: d.params,
    };
    dimerRows.push({
      spec,
      sequence: d.sequence,
      detail: `the 3' end of ${primerNames[ext]} pairs with ${primerNames[other]} over ${d.run} contiguous bp (ΔG37 ${d.dG.toFixed(1)} kcal/mol)`,
    });
    amplicons.push(spec);
  }

  // DMSO destabilises primer hairpins as it does template structure
  const tHairpin = p.annealC + DMSO_TM_PER_PCT * (input.dmsoPct ?? 0);
  const RT = (1.987 * (tHairpin + 273.15)) / 1000;
  const kinInput: KineticsInput = {
    primers: primers.map((s, i) => {
      const um = pairInputs[Math.floor(i / 2)]!.primerUm;
      const hp = hairpin(s, salt, tHairpin);
      return {
        seq: s,
        params: nnParams(s),
        unfolded: hp ? 1 / (1 + Math.exp(-hp.dG / RT)) : 1,
        um: um && um > 0 ? um : undefined,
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
      hotStart: input.hotStart ?? pol.hotStart,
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
    // evaluated with the start-of-run free Mg2+; pyrophosphate lowers it
    // late in the run, which would ease separation slightly (not modelled)
    a.denatureLogK = denatureLogK(pr.sequence, p.denatureC, salt);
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
  const name = (i: number) => primerNames[i]!;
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
      const tail = (s: typeof pr.fwd) =>
        !s.tail
          ? ""
          : pr.kind === "target"
            ? ` + ${s.tail}-nt 5' tail`
            : `, 5' ${s.tail} nt unpaired`;
      detail = `${pr.start + 1}–${pr.end} · ${name(pr.fwd.primer)} ${mm(pr.fwd)}${tail(pr.fwd)}, ${name(pr.rev.primer)} ${mm(pr.rev)}${tail(pr.rev)}`;
      const n = doublings(res.copies, a.templateCopies ?? 0);
      const e = errorSummary(pr.length, n, pol.errorRate);
      row = {
        template: records.length > 1 ? records[pr.record]!.name : undefined,
        pair: pr.pair,
        pairName: pr.pair != null && multiplex ? pairName(pr.pair) : undefined,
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
      primers: [a.primerA, a.primerB] as [number, number],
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
  const lengthsByPair = new Map<number, Set<number>>();
  for (const t of targets)
    lengthsByPair.set(
      t.pair ?? 0,
      (lengthsByPair.get(t.pair ?? 0) ?? new Set()).add(t.length),
    );
  if (records.length > 1 && [...lengthsByPair.values()].some((x) => x.size > 1))
    warnings.push({
      level: "info",
      text: "Chimeras are estimated only between targets of equal length (no alignment with indels).",
    });

  // Same pair, several templates (alleles, strains): amplification per
  // starting copy should match; if not, product ratios misreport the input
  for (const k of new Set(targets.map((t) => t.pair ?? 0))) {
    const per = targets
      .filter((t) => (t.pair ?? 0) === k && t.doublings != null)
      .map((t) => ({ t, fold: 2 ** t.doublings! }));
    if (per.length < 2) continue;
    const hi = per.reduce((a, b) => (b.fold > a.fold ? b : a));
    const lo = per.reduce((a, b) => (b.fold < a.fold ? b : a));
    if (hi.fold / lo.fold > 3)
      warnings.push({
        level: "info",
        text: `${multiplex ? `${pairName(k)}: ` : ""}${lo.t.template} is amplified ${hi.fold / lo.fold > 1000 ? ">1000" : (hi.fold / lo.fold).toFixed(0)}× less per starting copy than ${hi.t.template} (${lo.t.detail.split(" · ")[1]}), so product ratios do not reflect the input ratio. In an allele-specific (3'-mismatch) design that is the discrimination achieved (an extra penultimate mismatch sharpens it); otherwise it risks allele dropout in genotyping. Sequencing the product cannot reveal a variant under a primer either: the primer's bases are copied in.`,
      });
  }

  outcomeWarnings(
    warnings,
    rows,
    kinetics,
    allSites,
    input,
    pol,
    templateCopies,
    chimeras,
    intendedPairs,
    pairInputs.map((x) => x.name!),
  );
  // when the run already reports the dimer product, the primer report's
  // "can pair at a 3' end" notes repeat it (they stay in the primer report)
  const dimerNote = warnings.some((w) =>
    /^Primer dimers? expected/.test(w.text),
  );
  [
    ...reports.flatMap((x) => x.warnings),
    ...pairs.flatMap((x) => x.report.warnings),
  ]
    .filter(
      (w) => !(dimerNote && /pair (with itself )?at a 3' end/.test(w.text)),
    )
    .forEach((w) => warnings.push(w));
  const rtCoverage = input.rt
    ? intendedPairs.map((_, k) => {
        const t = kept.find((x) => x.kind === "target" && x.pair === k);
        return { pair: pairName(k), coverage: t ? rtCover(t) : 0 };
      })
    : undefined;
  const tgt = kept.find((x) => x.kind === "target");
  if (
    pol.proofreading &&
    kept.some((x) => [x.fwd, x.rev].some((st) => st.mismatchFrom3[0]! <= 1))
  )
    warnings.push({
      level: "info",
      text: `${pol.label.replace(/ \(proofreading\)/, "")} is a proofreading enzyme: it removes a mismatched primer 3' end and then extends, so mismatches at the 3' end barely slow priming (modelled at ×${PROOFREAD_3P_FACTOR}). Allele-specific (3'-mismatch) designs need a non-proofreading enzyme.`,
    });
  if (pol.aOverhang && tgt && templateCopies > 0)
    warnings.push({
      level: "info",
      text: `${pol.label} adds an untemplated 3' A to most products (${tgt.length + 1} bp strands): fine for TA cloning; blunt-end cloning needs the ends polished first.`,
    });
  if (input.rt)
    warnings.push({
      level: "info",
      text: `RT-PCR (${input.rt.priming} priming): ${rtCoverage!.map((c) => `${multiplex ? `${c.pair}: ` : ""}~${(c.coverage * 100).toPrecision(2)} %`).join(", ")} of RNA molecules become cDNA covering the amplicon. RT yields vary strongly between genes and priming strategies, so treat absolute numbers with care.`,
    });
  const order = { error: 0, warn: 1, info: 2 };
  warnings.sort((a, b) => order[a.level] - order[b.level]);

  return {
    errors,
    warnings,
    template: { seq: records[0]!.seq, name: records[0]!.name },
    templates,
    primers: reports,
    pair: pairs[0]!.report,
    pairs,
    primerNames,
    rtCoverage,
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
  bindingMinTm: number,
  input: SimulationInput,
  salt: SaltConditions,
  pairLabel = "",
  pair = 0,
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
  const who = pairLabel ? `${pairLabel}: a` : "A";
  if (p.touchdown && p.touchdown.startC > p.annealC && !pairLabel) {
    warnings.push({
      level: "info",
      text: `Touchdown: annealing starts at ${p.touchdown.startC} °C and drops ${p.touchdown.stepC} °C every ${p.touchdown.everyCycles} cycle(s) to ${p.annealC} °C. Early cycles favour fully matched sites; the warnings below refer to the final temperature.`,
    });
    // cycles spent well above the template-binding Tm do little priming
    let idle = 0;
    for (let c = 1; c <= p.cycles; c++)
      if (annealAt(p, c) > bindingMinTm + 3) idle++;
    if (idle >= 3)
      warnings.push({
        topic: "anneal",
        pair,
        loss: idle / p.cycles,
        level: idle >= 8 ? "warn" : "info",
        text: `The first ${idle} touchdown cycles anneal more than 3 °C above the lower template-binding Tm (${bindingMinTm.toFixed(1)} °C), where little priming happens; start the touchdown lower${bindingMinTm < minTm - 0.05 ? ", or for tailed primers use a step-up programme (low first, then high)" : ""}.`,
      });
  }
  const above = `${who}nnealing at ${p.annealC} °C is ${dTa.toFixed(1)} °C above the lower primer Tm (${minTm.toFixed(1)} °C)`;
  const tag = { topic: "anneal" as const, pair, loss: 1 - primed };
  if (primed < 0.3)
    warnings.push({
      level: "error",
      text: `${above}: only ~${pct} of sites are primed per cycle.${INDICATIVE}`,
      ...tag,
    });
  else if (primed < 0.6)
    warnings.push({
      level: "warn",
      text: `${above}: ~${pct} of sites primed per cycle, which slows amplification and delays Ct.${INDICATIVE}`,
      ...tag,
    });
  else if (primed < 0.85)
    warnings.push({
      ...tag,
      level: "info",
      text: `${above}: ~${pct} of sites primed per cycle, a modest loss of efficiency (a Ct of 25 would come ~${(25 * (Math.log(2) / Math.log(1 + primed) - 1)).toFixed(0)} cycles later) that matters little once the reaction plateaus.${INDICATIVE}`,
    });
  else if (dTa > 2)
    warnings.push({
      level: "info",
      text: `${above}. Primers still bind long enough to be extended (~${pct} per cycle), but there is little margin.`,
    });
  else if (p.annealC - bindingMinTm < -10)
    warnings.push({
      level: "info",
      text: `${who}nnealing at ${p.annealC} °C is ${(bindingMinTm - p.annealC).toFixed(1)} °C below the lower primer Tm${bindingMinTm < minTm - 0.05 ? " (template-binding part)" : ""}: partly matching sites can be primed. Check the product table for off-target products.`,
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
  intendedPairs: [number, number][],
  pairNames: string[],
) {
  const p = input.protocol;
  const multiplex = intendedPairs.length > 1;
  const exact = (pi: number) =>
    allSites.some((sites) =>
      sites.some((s) => s.primer === pi && s.mismatches === 0),
    );
  intendedPairs.forEach(([fi, ri], k) => {
    const pre = multiplex ? `${pairNames[k]}: ` : "";
    // largest target of this pair (mixtures can have several)
    const target = rows
      .filter((x) => x.kind === "target" && (x.pair ?? 0) === k)
      .sort((a, b) => b.massNg - a.massNg)[0];
    targetWarnings(
      warnings,
      pre,
      k,
      target,
      rows,
      kinetics,
      input,
      pol,
      templateCopies,
      () =>
        !exact(fi) || !exact(ri)
          ? `${!exact(fi) ? "the forward" : "the reverse"} primer has no exact binding site on the template`
          : "the exact sites do not face each other within 15 kb",
    );
  });
  if (multiplex) {
    // Compare amplification (product per starting template), not yield: a
    // pair whose template is 100× rarer is expected to end with less product
    const per = intendedPairs.map((_, k) => {
      const t = rows.filter((x) => x.kind === "target" && x.pair === k);
      const copies = t.reduce((s, x) => s + x.copies, 0);
      const start = t.reduce(
        (s, x) => s + (x.doublings != null ? x.copies / 2 ** x.doublings : 0),
        0,
      );
      return {
        mass: t.reduce((s, x) => s + x.massNg, 0),
        fold: start > 0 ? copies / start : 0,
        start,
      };
    });
    const folds = per.map((x) => x.fold).filter((f) => f > 0);
    const hi = Math.max(...folds);
    const lo = Math.min(...folds);
    if (folds.length > 1 && lo / hi < 0.2) {
      const weak = per.findIndex((x) => x.fold === lo);
      const strong = per.findIndex((x) => x.fold === hi);
      // if the weak pair already has its own priming problem, that is the
      // cause to fix, not competition
      const own = warnings.find(
        (w) =>
          (w.level === "error" || w.level === "warn") &&
          w.text.startsWith(`${pairNames[weak]}: `),
      );
      const ratio = hi / lo;
      const fold = ratio > 1000 ? ">1000" : ratio.toFixed(0);
      warnings.push({
        level: "warn",
        text: `Multiplex imbalance: ${pairNames[weak]} is amplified ${fold}× less per starting copy than ${pairNames[strong]} (${per[weak]!.mass < 0.1 ? "<0.1" : per[weak]!.mass.toFixed(1)} vs ${per[strong]!.mass.toFixed(1)} ng). ${own ? `The cause is ${pairNames[weak]}'s own priming problem (see its warning above); fix that first, since lowering the other pair's primers will not help.` : "Pairs compete for polymerase and dNTPs; lowering the dominant pair's primer concentration is the usual fix."}`,
      });
    } else {
      const masses = per.map((x) => x.mass);
      const mHi = Math.max(...masses);
      const mLo = Math.min(...masses);
      if (mHi > 0 && mLo / mHi < 0.2)
        warnings.push({
          level: "info",
          text: `Target yields differ ${mLo > 0 ? `${(mHi / mLo).toFixed(0)}×` : "widely"} across the multiplex, in line with their starting template amounts; the pairs themselves amplify comparably.`,
        });
    }
  }
  otherWarnings(warnings, rows, kinetics, input, templateCopies, chimeras);
  reconcileWarnings(
    warnings,
    rows,
    intendedPairs,
    multiplex ? pairNames : null,
    templateCopies,
    input.volumeUl,
    !!input.realTime,
  );
}

const fmtNg = (m: number) =>
  m < 0.1 ? "<0.1" : m < 10 ? m.toFixed(1) : m.toFixed(0);

/**
 * Reconcile the mechanism warnings (topic set) with the simulated outcome of
 * each primer pair's target.
 * - Good outcome (visible on a gel, and with a Cq in a real-time run): no
 *   errors; mild (< 30 % per-cycle loss) notes drop to info.
 * - Poor outcome: the dominant mechanism (largest per-cycle loss; early-only
 *   mechanisms count less unless they block priming) is escalated and gets
 *   the outcome. Competition is named instead only when a dimer or
 *   off-target product made by this pair's own primers outweighs the target
 *   tenfold and no mechanism explains the loss on its own (impact < 0.2,
 *   since a per-cycle loss compounds over the run); a
 *   large rival is otherwise mentioned as contributing.
 * - Reaction-wide notes (inhibitor, Mg2+) get one combined outcome sentence
 *   naming each affected pair.
 * - Borderline mechanisms (within the model's stated uncertainty) stay warn.
 */
function reconcileWarnings(
  warnings: Warning[],
  rows: ProductRow[],
  intendedPairs: [number, number][],
  pairNames: string[] | null,
  templateCopies: number,
  volumeUl: number,
  realTime: boolean,
) {
  if (templateCopies <= 0) return;
  const impact = (w: Warning) => {
    const l = w.loss ?? 0;
    return w.early && l < 0.95 ? 0.3 * l : l;
  };
  const shared = new Map<Warning, string[]>(); // reaction-wide → outcomes
  const sharedGood = new Map<Warning, boolean>();
  intendedPairs.forEach(([a, b], k) => {
    const target = rows
      .filter((x) => x.kind === "target" && (x.pair ?? 0) === k)
      .sort((x, y) => y.massNg - x.massNg)[0];
    if (!target) return;
    const pre = pairNames ? `${pairNames[k]}: ` : "";
    const m = target.massNg;
    const failed = m < 1;
    const noCq = realTime && m / volumeUl < THRESHOLD_NG_UL;
    const poor = failed || m < GEL_VISIBLE_NG || noCq;
    const own = warnings.filter((w) => w.topic && w.pair === k);
    const wide = warnings.filter((w) => w.topic && w.pair == null);
    for (const w of wide)
      sharedGood.set(w, (sharedGood.get(w) ?? true) && !poor);
    if (!poor) {
      for (const w of own) {
        if (w.level === "error") {
          w.level = "warn";
          w.text += ` In this run the target reaches ${fmtNg(m)} ng, so the cost is a later Ct and less product, not a failure.`;
        } else if (w.level === "warn" && (w.loss ?? 1) < 0.3) w.level = "info";
      }
      return;
    }
    const result = `the target reaches ${fmtNg(m)} ng${noCq ? " and would give no Cq" : ""}`;
    const rival = rows
      .filter(
        (x) =>
          x.kind !== "target" &&
          x.primers &&
          x.primers.every((i) => i === a || i === b),
      )
      .sort((x, y) => y.massNg - x.massNg)[0];
    const bigRival = rival && rival.massNg > 10 * Math.max(m, 0.01);
    const rivalName = rival
      ? rival.kind === "primer-dimer"
        ? "primer dimer"
        : `${rival.length} bp off-target product`
      : "";
    const dominant = [...own, ...wide].sort((x, y) => impact(y) - impact(x))[0];
    // a per-cycle loss compounds: 20 % over 30 cycles is a ~25-fold
    // shortfall, enough to explain a failure without the competitor
    if (bigRival && (!dominant || impact(dominant) < 0.2)) {
      warnings.push({
        level: failed ? "error" : "warn",
        text: `${pre}The ${rivalName} (${fmtNg(rival!.massNg)} ng) outcompetes the target for primers and polymerase. In this run ${result}.`,
      });
      for (const w of own) if (w.level === "error") w.level = "warn";
      return;
    }
    if (!dominant || impact(dominant) < 0.05) return;
    const extra = bigRival
      ? ` The ${rivalName} (${fmtNg(rival!.massNg)} ng) also competes.`
      : "";
    if (dominant.pair == null) {
      const list = shared.get(dominant) ?? [];
      list.push(`${pre}${result}${failed ? " (failed)" : ""}`);
      shared.set(dominant, list);
    } else {
      dominant.level = dominant.borderline ? "warn" : failed ? "error" : "warn";
      dominant.text += ` In this run ${result}.${dominant.borderline ? " That is the model's central estimate." : ""}${extra}`;
    }
    for (const w of own)
      if (w !== dominant && w.level === "error" && impact(w) < impact(dominant))
        w.level = "warn";
  });
  for (const [w, list] of shared) {
    const anyFailed = list.some((x) => x.endsWith("(failed)"));
    w.level = w.borderline ? "warn" : anyFailed ? "error" : "warn";
    w.text += ` In this run ${list.map((x) => x.replace(/ \(failed\)$/, "")).join("; ")}.`;
  }
  // reaction-wide notes when every pair did well
  for (const [w, good] of sharedGood)
    if (good && !shared.has(w)) {
      if (w.level === "error") w.level = "warn";
      else if (w.level === "warn" && (w.loss ?? 1) < 0.3) w.level = "info";
    }
}

function targetWarnings(
  warnings: Warning[],
  pre: string,
  pair: number,
  target: ProductRow | undefined,
  rows: ProductRow[],
  kinetics: KineticsResult,
  input: SimulationInput,
  pol: Polymerase,
  templateCopies: number,
  whyMissing: () => string,
) {
  const p = input.protocol;
  if (!target) {
    if (templateCopies > 0 || !input.rt)
      warnings.push({
        level: "error",
        text: `${pre}No intended product: ${whyMissing()}.`,
      });
  } else {
    const k = rows.indexOf(target);
    const ft = target.features;
    const pr = target.product;
    if (pr?.mismatched) {
      const f = pr.fwd.extensionFactor * pr.rev.extensionFactor;
      const who =
        pr.fwd.mismatches && pr.rev.mismatches
          ? "Neither primer has an exact site"
          : `The ${pr.fwd.mismatches ? "forward" : "reverse"} primer has no exact site`;
      warnings.push({
        level: target.massNg < 1 ? "error" : f < 0.5 ? "warn" : "info",
        text: `${pre}${who} on this template; the intended product forms through mismatched sites (${target.detail.split(" · ")[1]}). ${f < 0.5 ? "Expect a later Ct" : "Expect little effect"}${target.massNg < 1 ? " and little product" : ", since products soon carry the primer sequence"}; check the sequence or allele. The product carries the primer's bases at those positions, so sequencing the amplicon will not show a variant under the primer.`,
      });
    }
    // completion at the final annealing temperature (later cycles, incl.
    // after a touchdown), with the dNTP-limited rate, as the hint uses
    const vExt =
      rateAt(pol, p.extendC) *
      (input.dntpUm / (DNTP_KM_UM + input.dntpUm) / (200 / (DNTP_KM_UM + 200)));
    const stall = Math.max(ft?.pauseA ?? 0, ft?.pauseB ?? 0);
    const fExt = extensionCompletion(
      target.length,
      p.extendS + rampCredit(p.annealC, p.extendC),
      vExt,
      pol.processivityNt,
      stall,
    );
    const tagged = <T extends Warning>(w: T) => ({ ...w, pair });
    if (fExt < 0.95 && stall > p.extendS) {
      warnings.push({
        topic: "extension",
        pair,
        loss: 1 - fExt,
        level: "error",
        text: `${pre}Template secondary structure blocks extension of the ${target.length} bp product${ft?.worstHairpinDG != null ? ` (hairpin ΔG ${ft.worstHairpinDG.toFixed(1)} kcal/mol at ${p.extendC} °C)` : ""}. Longer extension will not fix this; DMSO, a higher extension temperature or primers that avoid the structure can.`,
      });
    } else if (fExt < 0.95) {
      // time for 95 % completion under the same model, less the ramp credit
      const pause = Math.max(ft?.pauseA ?? 0, ft?.pauseB ?? 0);
      const need = Math.ceil(
        extensionTimeFor(0.95, target.length, vExt, pol.processivityNt, pause) -
          rampCredit(p.annealC, p.extendC),
      );
      warnings.push({
        topic: "extension",
        pair,
        loss: 1 - fExt,
        level: fExt < 0.5 ? "error" : fExt < 0.8 ? "warn" : "info",
        text: `${pre}Extension of ${p.extendS} s is short for the ${target.length} bp product with ${pol.label} (only ~${Math.round(fExt * 100)} % of strands finish per cycle). Try ≥ ${need} s.`,
      });
    }
    if (ft) {
      if (ft.denature < 0.9)
        warnings.push(
          tagged({
            topic: "denature",
            loss: 1 - ft.denature,
            // within the ±2 °C uncertainty of long-DNA melting the outcome
            // can be anything from little product to a normal band
            borderline: ft.domainTm - p.denatureC <= 2,
            level: ft.denature < 0.3 ? "error" : "warn",
            text: `${pre}The target has a GC-rich domain (strand separation Tm ≈ ${ft.domainTm.toFixed(1)} °C in this buffer): at ${p.denatureC} °C only ~${Math.round(ft.denature * 100)} % of product separates per cycle at plateau concentration (more while product is scarce), which delays and caps the product.${ft.domainTm - p.denatureC <= 2 ? ` That is within the ~±2 °C uncertainty of long-DNA melting in PCR buffer, so the real result can range from little product to a normal band.` : " Long-DNA melting in PCR buffer is uncertain by ~±2 °C."} Raise the denaturation temperature, add DMSO, or lower Mg²⁺.`,
          }),
        );
      if (ft.siteLoss > 0.2)
        warnings.push(
          tagged({
            topic: "structure",
            loss: ft.siteLoss,
            early: true,
            level: ft.siteLoss > 0.6 ? "error" : "warn",
            text: `${pre}Template secondary structure competes with a primer for its site on the original template at ${p.annealC} °C${ft.siteDG != null ? ` (ΔG ${ft.siteDG.toFixed(1)} kcal/mol)` : ""}: priming there drops by ~${Math.round(ft.siteLoss * 100)} %. This slows the first copies; products made later are short and fold less.`,
          }),
        );
      const pause = Math.max(ft.pauseA, ft.pauseB);
      if (
        pause > 0.2 * p.extendS &&
        pause <= p.extendS &&
        ft.worstHairpinDG != null
      )
        warnings.push({
          level: "warn",
          text: `${pre}Secondary structure inside the amplicon (strongest hairpin ΔG ${ft.worstHairpinDG.toFixed(1)} kcal/mol at ${p.extendC} °C) stalls the polymerase for ~${pause < 10 ? pause.toFixed(1) : Math.round(pause)} s per strand.`,
        });
      if (ft.integrity < 0.5)
        warnings.push({
          level: ft.integrity < 0.1 ? "error" : "warn",
          text: `${pre}Template fragmentation: only ~${(ft.integrity * 100).toPrecision(2)} % of template molecules are intact over the ${target.length} bp amplicon. Shorter amplicons work better on degraded DNA.`,
        });
    }
    if (target.massNg < 5 && templateCopies > 0)
      warnings.push({
        level: "warn",
        text: `${pre}Little target product (${fmtNg(target.massNg)} ng): it may not be visible on a gel.`,
      });
    if (pol.id === "taq" && target.length > 3000)
      warnings.push({
        level: "info",
        text: `${pre}Taq alone is unreliable above ~3 kb (it cannot repair misincorporations that stall it, and depurination at 94–95 °C breaks long templates); long-range blends with a proofreading enzyme are the usual choice. The model does not capture this.`,
      });
    if (target.errorFree != null && target.doublings)
      warnings.push({
        level: target.errorFree < 0.3 ? "warn" : "info",
        text: `${pre}${pol.label}: ~${Math.round((1 - target.errorFree) * 100)} % of target molecules carry at least one polymerase error after ~${target.doublings.toFixed(0)} doublings (${target.mutationsPerMolecule!.toFixed(2)} per molecule on average).${target.errorFree < 0.7 && !pol.proofreading ? " For cloning or sequencing single molecules, a proofreading enzyme gives far more error-free product." : ""}`,
      });
  }
}

function otherWarnings(
  warnings: Warning[],
  rows: ProductRow[],
  kinetics: KineticsResult,
  input: SimulationInput,
  templateCopies: number,
  chimeras: ChimeraRow[],
) {
  const p = input.protocol;
  const targetMass = Math.max(
    0,
    ...rows.filter((x) => x.kind === "target").map((x) => x.massNg),
  );
  const left = kinetics.cycles.at(-1)?.enzymeActivity ?? 1;
  if (left < 0.5)
    warnings.push({
      level: left < 0.2 ? "warn" : "info",
      text: `Heat inactivation: denaturing at ${p.denatureC} °C for ${p.denatureS} s over ${p.cycles} cycles leaves ~${Math.round(left * 100)} % of the polymerase active by the end, which lowers the plateau and, at low input, delays Ct. A shorter or cooler denaturation, or a more thermostable enzyme, keeps more.`,
    });
  const ref = Math.max(targetMass, 5);
  for (const row of rows) {
    // ~5 ng is about the least a band needs to be seen on an EtBr/SYBR gel
    if (row.kind === "off-target" && row.massNg > 0.1 * ref)
      warnings.push(
        row.massNg >= GEL_VISIBLE_NG
          ? {
              level: "warn",
              text: `Off-target product of ${row.length} bp expected (~${row.massNg.toFixed(0)} ng; ${row.label}${row.template ? `, ${row.template}` : ""}; ${row.detail}).`,
            }
          : {
              level: "info",
              text: `Minor off-target product of ${row.length} bp (~${row.massNg.toFixed(1)} ng, likely below gel detection but it adds to SYBR signal; ${row.label}; ${row.detail}).`,
            },
      );
  }
  // one note for all primer dimers that reach the gel
  const dimers = rows.filter((x) => x.kind === "primer-dimer" && x.massNg > 2);
  if (dimers.length) {
    const weak =
      templateCopies < 1000 &&
      dimers.some((x) => /ΔG37 -[0-4]\./.test(x.detail));
    warnings.push({
      level: "warn",
      text: `Primer dimer${dimers.length > 1 ? "s" : ""} expected: ${dimers.map((x) => `~${x.length} bp, ${x.massNg < 10 ? x.massNg.toFixed(1) : x.massNg.toFixed(0)} ng (${x.detail})`).join("; ")}.${weak ? " Some overlaps are weak (the primer report does not flag them), but with little template they are the main thing left to amplify." : ""} Dimer amounts rest on assumed seeding rates: read them as indicative.`,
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
      topic: "chemistry",
      loss: 1 - mgActivity(mgFreeMm),
      level: "warn",
      text: `Only ~${mgFreeMm.toFixed(2)} mM Mg²⁺ is free after dNTP binding: polymerase activity is reduced.${INDICATIVE}`,
    });
  if ((input.dmsoPct ?? 0) > 5)
    warnings.push({
      level: (input.dmsoPct ?? 0) >= 10 ? "warn" : "info",
      text: `${input.dmsoPct} % DMSO: above ~5 % DMSO also inhibits the polymerase (Taq loses roughly half its activity near 10 %); only its effect on melting is modelled, so expect less product than shown.`,
    });
  if (input.mgMm >= 4)
    warnings.push({
      level: input.mgMm >= 6 ? "warn" : "info",
      text: `${input.mgMm} mM Mg²⁺: in the model this raises primer Tm and the stability of partly matched sites, so off-target products grow where such sites exist. In practice high Mg²⁺ also lowers polymerase fidelity and, above roughly 6–8 mM, inhibits the enzyme; neither is modelled, so expect more smearing and errors than shown.`,
    });
  const inh = input.inhibitorActivity ?? 1;
  if (inh < 1)
    warnings.push({
      topic: "inhibitor",
      loss: 1 - enzymeAvailability(inh),
      level: inh < 0.3 ? "warn" : "info",
      text: `Inhibitors leave ~${Math.round(inh * 100)} % polymerase activity: lower efficiency and a later Ct. Diluting the template dilutes the inhibitor too.${INDICATIVE}`,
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
