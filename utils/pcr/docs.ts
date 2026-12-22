// Helpers for the documentation pages (how-it-works, validation): numbers
// derived from the published benchmarks, so the prose cannot drift from them.
import SENSITIVITY from "~/data/sensitivity.json";
import MISMATCH_FIT from "~/data/mismatch-fit.json";
import {
  BENCHMARKS,
  DILUTION_BENCHMARK,
  LOW_COPY_BENCHMARK,
} from "~/utils/pcr/benchmarks";

export { MISMATCH_FIT };

const sensMu = (p: string, o: string) =>
  (SENSITIVITY.morris as Record<string, any>[]).find((m) => m.param === p)![o]
    .muStar as number;
export const sensCqMax = Math.max(
  ...(SENSITIVITY.morris as Record<string, any>[]).map((m) => m.cq.muStar),
);
export const sensDominant = [
  { label: "Annealing above the primer Tm (ΔCq, 68 vs 60 °C)", param: "Primer capture rate", mu: sensMu("kCapture", "dCqTa") },
  { label: "Cq at 1 mM Mg²⁺", param: "Mg²⁺ dependence of the enzyme", mu: sensMu("mgKMm", "cqLowMg") },
  { label: "Cq shift from an inhibitor", param: "Enzyme excess", mu: sensMu("enzymeExcessK", "dCqInhib") },
  { label: "No-template Cq of primer dimers (no hot start)", param: "Set-up dimer seeding", mu: sensMu("dimerSetupEps", "dimerNtc") },
];

export const signed = (v: number) => `${v >= 0 ? "+" : "−"}${Math.abs(v).toFixed(2)}`;
export const dilutionMeans = {
  model:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.modelMae, 0) /
    DILUTION_BENCHMARK.length,
  ideal:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.idealMae, 0) /
    DILUTION_BENCHMARK.length,
  e100:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.e100Mae, 0) /
    DILUTION_BENCHMARK.length,
  e90:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.e90Mae, 0) /
    DILUTION_BENCHMARK.length,
  mak2:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.mak2Mae, 0) /
    DILUTION_BENCHMARK.length,
  winsMak2: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.mak2Mae).length,
  winsE100: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.e100Mae).length,
  winsE90: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.e90Mae).length,
};

export const benchFmt = (v: number) => (v < 0.005 ? "< 0.01" : v.toFixed(2));
export const ciText = (c: readonly number[]) =>
  `${c[0]!.toFixed(2)}–${c[1]!.toFixed(2)}`;
export const lowCopyFloor = (() => {
  const sds = LOW_COPY_BENCHMARK.slice(1).map((r) => r.observedSd);
  return [Math.min(...sds).toFixed(2), Math.max(...sds).toFixed(2)];
})();
export const dimerRow = (id: string) => BENCHMARKS.find((b) => b.id === id)!;
export const dimerBias = dimerRow("homodimerDG").bias.toFixed(2);
