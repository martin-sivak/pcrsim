// =============================================================================
// One full run for the page: the reaction, its no-template control,
// (optionally) Monte Carlo replicates and the real-time PCR read-outs.
// Shared by the Web Worker, the main-thread fallback and server-side
// rendering, so all three agree.
// =============================================================================

import { POLYMERASES, simulateAmplification } from "./kinetics";
import {
  analyzeProbe,
  curveEfficiency,
  PROBE_THRESHOLD_FRACTION,
  probeSignal,
  reactionMelt,
  standardCurve,
  sybrSignal,
  thresholdCycle,
  type Chemistry,
  type ProbeReport,
  type QpcrOptions,
  type ReactionMelt,
  type StandardCurve,
} from "./qpcr";
import {
  simulate,
  type SimulationInput,
  type SimulationResult,
} from "./simulate";
import {
  monteCarlo,
  TECHNICAL_SD_CQ,
  type MonteCarloResult,
} from "./stochastic";
import { parseSequence, parseTemplates } from "./sequence";

/**
 * Nested PCR: round 1 with the outer primers, then `transferUl` of the round-1
 * reaction (all products and leftover template) seeds round 2 with the
 * primers in `input`. Carried-over outer primers are ignored (a 1–2 µL
 * transfer dilutes them ~50×); carried-over inhibitor is diluted likewise.
 */
export interface NestedOptions {
  outerForward: string;
  outerReverse: string;
  round1Cycles: number;
  transferUl: number;
}

/** Gradient: the same reaction at evenly spaced annealing temperatures */
export interface GradientOptions {
  fromC: number;
  toC: number;
  lanes: number;
}

export interface GradientLane {
  annealC: number;
  /** Final copies and mass per product (same order as main.products) */
  copies: number[];
  massNg: number[];
  primerMassNg: number[];
  ct: number | null;
  targetNg: number;
  otherNg: number;
}

export interface RunRequest {
  input: SimulationInput;
  nested?: NestedOptions | null;
  gradient?: GradientOptions | null;
  /** Number of Monte Carlo replicates; 0 = off */
  replicates: number;
  /** Real-time PCR read-outs; omitted = end-point PCR */
  qpcr?: QpcrOptions | null;
}

export interface QpcrResult {
  chemistry: Chemistry;
  /** Per-cycle signal: ng/µL dsDNA (SYBR) or fraction of probe cleaved */
  signal: number[];
  ntcSignal: number[] | null;
  threshold: number;
  cq: number | null;
  ntcCq: number | null;
  curveEfficiency: number | null;
  probe?: ProbeReport;
  probeError?: string;
  melt: ReactionMelt | null;
  ntcMelt: ReactionMelt | null;
  standard: StandardCurve | null;
}

export interface RunResult {
  main: SimulationResult;
  /** Round 1 of a nested PCR */
  round1?: SimulationResult | null;
  transferFraction?: number;
  gradient?: GradientLane[] | null;
  ntc: SimulationResult | null;
  mc: MonteCarloResult | null;
  qpcr: QpcrResult | null;
  ms: number;
}

export function runAll({
  input: original,
  replicates,
  qpcr,
  nested,
  gradient,
}: RunRequest): RunResult {
  const t0 = Date.now();
  let input = original;
  let round1: SimulationResult | null = null;
  let transferFraction: number | undefined;
  if (nested) {
    const r1 = nestedRound1(original, nested);
    round1 = r1.result;
    transferFraction = r1.fraction;
    if (r1.round2) input = r1.round2;
  }
  // a real-time run judges outcomes by whether the target gives a Cq
  if (qpcr) input = { ...input, realTime: true };
  const main =
    round1 && !round1.errors.length
      ? simulate(input)
      : (round1 ?? simulate(input));
  // The NTC only needs primer-derived products: skip template-structure scans
  const ntc = main.errors.length
    ? null
    : simulate({ ...input, templateAmount: 0, fast: true });
  let mc: MonteCarloResult | null = null;
  if (replicates > 0 && main.kinetics) {
    const k = main.products.findIndex((p) => p.kind === "target");
    const amp = main.kineticsInput?.amplicons[k];
    if (k >= 0 && amp)
      mc = monteCarlo(
        main.kinetics,
        k,
        amp.length,
        input.volumeUl,
        amp.templateCopies ?? main.templateCopies ?? 0,
        replicates,
        12345,
        TECHNICAL_SD_CQ,
      );
  }
  const q = qpcr && main.kinetics ? realTime(main, ntc, input, qpcr) : null;
  const lanes =
    gradient && main.kineticsInput ? gradientLanes(main, gradient) : null;
  return {
    main,
    round1,
    transferFraction,
    gradient: lanes,
    ntc,
    mc,
    qpcr: q,
    ms: Date.now() - t0,
  };
}

function nestedRound1(input: SimulationInput, n: NestedOptions) {
  const r1Input: SimulationInput = {
    ...input,
    forward: n.outerForward,
    reverse: n.outerReverse,
    extraPairs: [],
    protocol: {
      ...input.protocol,
      cycles: Math.max(1, Math.round(n.round1Cycles)),
    },
  };
  const result = simulate(r1Input);
  const fraction = Math.min(1, Math.max(0, n.transferUl / input.volumeUl));
  if (result.errors.length) return { result, fraction, round2: null };
  // Round-2 template: round-1 products and leftover template, scaled by the transfer
  // primer dimers of the outer pair are carried over too, but the inner
  // primers cannot use them; leaving them out keeps the round-2 template
  // count meaningful
  const parts: { name: string; seq: string; copies: number }[] = result.products
    .filter((p) => p.sequence && p.copies > 0 && p.kind !== "primer-dimer")
    .sort((a, b) => b.copies - a.copies)
    .slice(0, 6)
    .map((p) => ({
      name: `round1-${p.kind}-${p.length}bp`,
      seq: p.sequence!,
      copies: p.copies * fraction,
    }));
  (result.templates ?? []).forEach((t, i) => {
    const rec = parseTemplates(input.template).records[i];
    if (rec && t.copies > 0)
      parts.push({
        name: `carried-over-template-${i + 1}`,
        seq: rec.seq,
        copies: t.copies * fraction,
      });
  });
  const total = parts.reduce((s, x) => s + x.copies, 0);
  const fasta = parts
    .map(
      (x) =>
        `>${x.name} fraction=${total > 0 ? x.copies / total : 0}\n${x.seq}`,
    )
    .join("\n");
  const a0 = input.inhibitorActivity ?? 1;
  const round2: SimulationInput = {
    ...input,
    template: fasta || ">empty\nN",
    templateAmount: total,
    templateUnit: "copies",
    moleculeLengthBp: undefined,
    circular: false,
    rt: null,
    templateFragmentBp: undefined,
    inhibitorActivity: a0 >= 1 ? 1 : 1 / (1 + (1 / a0 - 1) * fraction),
  };
  return { result, fraction, round2 };
}

function gradientLanes(
  main: SimulationResult,
  g: GradientOptions,
): GradientLane[] {
  const base = main.kineticsInput!;
  const n = Math.max(2, Math.min(12, Math.round(g.lanes)));
  const out: GradientLane[] = [];
  for (let i = 0; i < n; i++) {
    const t = g.fromC + ((g.toC - g.fromC) * i) / (n - 1);
    const k = simulateAmplification({
      ...base,
      protocol: { ...base.protocol, annealC: +t.toFixed(1), touchdown: null },
    });
    const massNg = k.amplicons.map((a) => a.massNg);
    out.push({
      annealC: +t.toFixed(1),
      copies: k.amplicons.map((a) => a.copies),
      massNg,
      primerMassNg: k.primerMassNg,
      ct: k.ct,
      targetNg: massNg.reduce(
        (s, m, j) => s + (main.products[j]?.kind === "target" ? m : 0),
        0,
      ),
      otherNg: massNg.reduce(
        (s, m, j) => s + (main.products[j]?.kind !== "target" ? m : 0),
        0,
      ),
    });
  }
  return out;
}

function realTime(
  main: SimulationResult,
  ntc: SimulationResult | null,
  input: SimulationInput,
  opts: QpcrOptions,
): QpcrResult {
  const k = main.kinetics!;
  const pol =
    POLYMERASES.find((p) => p.id === input.polymeraseId) ?? POLYMERASES[0]!;
  const salt = main.salt!;
  const p = input.protocol;
  const productsFor = (r: SimulationResult) =>
    r.products.map((x) => ({
      sequence: x.sequence,
      kind: x.kind,
      length: x.length,
      copies: x.copies,
      primerLengths: x.product
        ? ([
            r.primers![x.product.fwd.primer]!.length,
            r.primers![x.product.rev.primer]!.length,
          ] as [number, number])
        : undefined,
    }));

  let signal: number[];
  let ntcSignal: number[] | null = null;
  let threshold: number;
  let cqOf: (kr: typeof k) => number | null;
  let probe: ProbeReport | undefined;
  let probeError: string | undefined;

  if (opts.chemistry === "probe") {
    const parsed = parseSequence(opts.probe ?? "");
    const probeUm = opts.probeUm ?? 0.25;
    threshold = PROBE_THRESHOLD_FRACTION;
    if (parsed.errors.length || parsed.seq.length < 12) {
      probeError =
        parsed.errors[0] ?? "Enter a probe sequence (5'→3', at least 12 nt).";
      signal = k.cycles.map(() => 0);
      cqOf = () => null;
    } else {
      probe = analyzeProbe(
        parsed.seq,
        productsFor(main),
        main.primers!.map((x) => x.tm),
        salt,
        pol,
        p.extendC,
        probeUm,
      );
      const sites = probe.sites;
      const sig = (kr: typeof k) =>
        probeSignal(kr, sites, pol, salt, p.extendC, probeUm, input.volumeUl);
      signal = sig(k);
      cqOf = (kr) => thresholdCycle(sig(kr), threshold);
      if (ntc?.kinetics) {
        const ntcSites = analyzeProbe(
          parsed.seq,
          productsFor(ntc),
          ntc.primers!.map((x) => x.tm),
          salt,
          pol,
          p.extendC,
          probeUm,
        ).sites;
        ntcSignal = probeSignal(
          ntc.kinetics,
          ntcSites,
          pol,
          salt,
          p.extendC,
          probeUm,
          input.volumeUl,
        );
      }
    }
  } else {
    threshold = k.threshold;
    signal = sybrSignal(k);
    ntcSignal = ntc?.kinetics ? sybrSignal(ntc.kinetics) : null;
    cqOf = (kr) => kr.ct;
  }

  const standard =
    opts.dilution && main.kineticsInput && main.templateCopies
      ? standardCurve(
          main.kineticsInput,
          cqOf,
          opts.dilution.factor,
          opts.dilution.points,
        )
      : null;

  const melt =
    opts.chemistry === "sybr"
      ? reactionMelt(productsFor(main), salt, input.volumeUl)
      : null;
  const ntcMelt =
    opts.chemistry === "sybr" && ntc
      ? reactionMelt(productsFor(ntc), salt, input.volumeUl)
      : null;

  return {
    chemistry: opts.chemistry,
    signal,
    ntcSignal,
    threshold,
    cq: thresholdCycle(signal, threshold),
    ntcCq: ntcSignal ? thresholdCycle(ntcSignal, threshold) : null,
    curveEfficiency: curveEfficiency(signal, threshold),
    probe,
    probeError,
    melt,
    ntcMelt,
    standard,
  };
}
