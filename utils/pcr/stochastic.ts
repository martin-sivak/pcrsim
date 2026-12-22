// =============================================================================
// Monte Carlo replicates for low template input.
//
// Two sources of replicate-to-replicate variation dominate at low copy
// number (Peccoud & Jacob 1996 Biophys J 71:101):
//   1. Sampling: the number of template molecules in a reaction is Poisson
//      distributed around the mean (so P(no template) = e^(−λ)).
//   2. Early amplification is a branching process: in cycle k each molecule
//      is copied with probability E_k, so X_{k+1} = X_k + Binomial(X_k, E_k).
// The reference is the target's own threshold crossing (extrapolated in log
// space when the mean curve does not reach the threshold within the run).
// We run that process with the per-cycle efficiencies E_k of the
// deterministic model until the expected count passes 10⁴ molecules (after
// which relative fluctuations are negligible), then express the replicate's
// deviation from the expectation as a Ct shift on the deterministic curve:
//   Ct_rep = Ct_det − log(X_rep / E[X]) / log(1 + E_early).
// 3. Technical noise (pipetting, plate position, optics): a constant Cq SD
//    added to every detected replicate. TECHNICAL_SD_CQ = 0.14 cycles is the
//    observed SD at 15 000 copies in Ruijter et al. 2013 (dil4reps94), where
//    sampling noise is negligible (one number from data; benchmarks.ts
//    LOW_COPY_BENCHMARK, withTechnicalSd).
// Assumptions: plateau behaviour is deterministic; stochastic seeding of
// long products is folded into the per-molecule efficiency; only the target
// product is sampled (primer-dimer signal in negative replicates is ignored).
// =============================================================================

import { binomial, mulberry32, poisson } from "./math";
import { THRESHOLD_NG_UL, type KineticsResult } from "./kinetics";
import { AVOGADRO, BP_MASS } from "./sequence";

/** Cq SD of technical noise, cycles (see header) */
export const TECHNICAL_SD_CQ = 0.14;

export interface MonteCarloResult {
  replicates: number;
  meanCopies: number;
  /** Ct per replicate; null = target not detected */
  cts: (number | null)[];
  detected: number;
  /** Deterministic (mean-input) target Ct used as the reference */
  referenceCt: number | null;
  /** Fraction of replicates with no template molecule, expected e^(−λ) */
  dropout: number;
  meanCt: number | null;
  sdCt: number | null;
  /** Initial copies drawn per replicate */
  startCopies: number[];
}

const SWITCH_COPIES = 1e4;

/**
 * Cycle at which the target alone crosses the threshold, extrapolated from
 * the last growing cycle if the deterministic (mean) curve never gets there.
 */
export function targetCt(
  kinetics: KineticsResult,
  targetIndex: number,
  lengthBp: number,
  volumeUl: number,
): number | null {
  const amp = kinetics.amplicons[targetIndex]!;
  const sig = kinetics.cycles.map(
    (c) =>
      (c.copies[targetIndex]! * lengthBp * BP_MASS * 1e9) / AVOGADRO / volumeUl,
  );
  for (let k = 1; k < sig.length; k++) {
    if (sig[k]! >= THRESHOLD_NG_UL && sig[k - 1]! < THRESHOLD_NG_UL) {
      const a = sig[k - 1]!;
      const b = sig[k]!;
      return a > 0
        ? k - 1 + Math.log(THRESHOLD_NG_UL / a) / Math.log(b / a)
        : k;
    }
  }
  const last = sig.length - 1;
  if (
    sig[last]! >= THRESHOLD_NG_UL ||
    !(sig[last]! > 0) ||
    amp.earlyEfficiency <= 0
  )
    return null;
  return (
    last +
    Math.log(THRESHOLD_NG_UL / sig[last]!) / Math.log(1 + amp.earlyEfficiency)
  );
}

export function monteCarlo(
  kinetics: KineticsResult,
  targetIndex: number,
  lengthBp: number,
  volumeUl: number,
  meanCopies: number,
  replicates = 500,
  seed = 12345,
  technicalSd = 0,
): MonteCarloResult {
  const rnd = mulberry32(seed);
  // standard normal (Box–Muller), drawn only when technical noise is on so
  // the sampling stream is unchanged otherwise
  const gauss = () =>
    Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
  const amp = kinetics.amplicons[targetIndex]!;
  const nCycles = kinetics.cycles.length - 1;
  const early = amp.earlyEfficiency > 0 ? amp.earlyEfficiency : 0;
  // Efficiency of the defined product per cycle; the lag cycles (no product
  // yet in the deterministic model) use the early-phase efficiency
  const E = Array.from({ length: nCycles }, (_, k) => {
    const e = amp.efficiencyByCycle[k];
    return e != null && e > 0 ? Math.min(1, e) : early;
  });
  const ctDet = targetCt(kinetics, targetIndex, lengthBp, volumeUl);
  const cts: (number | null)[] = [];
  const starts: number[] = [];
  let zero = 0;

  for (let r = 0; r < replicates; r++) {
    const n0 = poisson(meanCopies, rnd);
    starts.push(n0);
    if (n0 === 0 || ctDet == null || early <= 0) {
      if (n0 === 0) zero++;
      cts.push(n0 === 0 || ctDet == null ? null : ctDet);
      continue;
    }
    let x = n0;
    let expected = meanCopies;
    for (let k = 0; k < nCycles && expected < SWITCH_COPIES; k++) {
      x += binomial(x, E[k]!, rnd);
      expected *= 1 + E[k]!;
    }
    let ct = ctDet - Math.log(x / expected) / Math.log(1 + early);
    if (technicalSd > 0) ct += technicalSd * gauss();
    cts.push(ct <= nCycles ? ct : null);
  }

  const det = cts.filter((c): c is number => c != null);
  const mean = det.length ? det.reduce((a, b) => a + b, 0) / det.length : null;
  const sd =
    det.length > 1 && mean != null
      ? Math.sqrt(
          det.reduce((a, b) => a + (b - mean) ** 2, 0) / (det.length - 1),
        )
      : null;
  return {
    replicates,
    meanCopies,
    referenceCt: ctDet,
    cts,
    detected: det.length / replicates,
    dropout: zero / replicates,
    meanCt: mean,
    sdCt: sd,
    startCopies: starts,
  };
}
