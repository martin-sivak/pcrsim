// =============================================================================
// One full run for the page: the reaction, its no-template control and
// (optionally) Monte Carlo replicates. Shared by the Web Worker, the
// main-thread fallback and server-side rendering, so all three agree.
// =============================================================================

import {
  simulate,
  type SimulationInput,
  type SimulationResult,
} from "./simulate";
import { monteCarlo, type MonteCarloResult } from "./stochastic";

export interface RunRequest {
  input: SimulationInput;
  /** Number of Monte Carlo replicates; 0 = off */
  replicates: number;
}

export interface RunResult {
  main: SimulationResult;
  ntc: SimulationResult | null;
  mc: MonteCarloResult | null;
  ms: number;
}

export function runAll({ input, replicates }: RunRequest): RunResult {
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
  return { main, ntc, mc, ms: Date.now() - t0 };
}
