// =============================================================================
// One full run for the page: the reaction, its no-template control,
// (optionally) Monte Carlo replicates and the real-time PCR read-outs.
// Shared by the Web Worker, the main-thread fallback and server-side
// rendering, so all three agree.
// =============================================================================

import { POLYMERASES } from "./kinetics";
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
import { monteCarlo, type MonteCarloResult } from "./stochastic";
import { parseSequence } from "./sequence";

export interface RunRequest {
  input: SimulationInput;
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
  ntc: SimulationResult | null;
  mc: MonteCarloResult | null;
  qpcr: QpcrResult | null;
  ms: number;
}

export function runAll({ input, replicates, qpcr }: RunRequest): RunResult {
  const t0 = Date.now();
  const main = simulate(input);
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
      );
  }
  const q = qpcr && main.kinetics ? realTime(main, ntc, input, qpcr) : null;
  return { main, ntc, mc, qpcr: q, ms: Date.now() - t0 };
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
