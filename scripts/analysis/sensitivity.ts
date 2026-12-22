// npm run sensitivity: global (Morris elementary effects) and one-at-a-time
// sensitivity of model outputs to every assumed or calibrated constant of the
// kinetics (kinetics.ts DEFAULT_PARAMS), over the plausible ranges below.
// Writes data/sensitivity.json, which the paper and the page quote.
//
// Morris (1991) Technometrics 33:161, with the μ* of Campolongo et al.
// (2007) Environ Model Softw 22:1509: r trajectories on a p-level grid,
// Δ = p/(2(p−1)); EE_i = [y(x + Δe_i) − y(x)]/Δ, so an effect is the output
// change over the parameter's whole range (log range for log parameters).
import { writeFileSync } from "node:fs";
import {
  DEFAULT_PARAMS,
  simulateAmplification,
  withParams,
  type KineticsInput,
  type ModelParams,
} from "../../utils/pcr/kinetics";
import { EXAMPLES } from "../../utils/pcr/examples";
import {
  DEFAULT_PROTOCOL,
  QPCR_PRESET,
  simulate,
  type SimulationInput,
} from "../../utils/pcr/simulate";
import { mulberry32 } from "../../utils/pcr/math";

type Range = { lo: number; hi: number; log: boolean; basis: string };
export const RANGES: Record<keyof ModelParams, Range> = {
  kCapture: { lo: 0.1, hi: 2.5, log: true, basis: "s⁻¹; primer capture by polymerase once bound" },
  qIntrinsic: { lo: 0.9, hi: 0.995, log: false, basis: "intrinsic per-cycle success" },
  rateCv: { lo: 0.1, hi: 0.5, log: false, basis: "spread of per-molecule extension rates" },
  rebindS: { lo: 0.05, hi: 1, log: true, basis: "s; k_on 1e8–1e9 M⁻¹s⁻¹ at 10–20 nM enzyme" },
  dntpKmUm: { lo: 5, hi: 50, log: true, basis: "µM per dNTP, Michaelis constant" },
  mgKMm: { lo: 0.1, hi: 0.6, log: true, basis: "mM free Mg²⁺ for half activity" },
  kaMgPpi: { lo: 3e4, hi: 3e5, log: true, basis: "M⁻¹, Mg²⁺–pyrophosphate association" },
  inhibitionNgUl: { lo: 5, hi: 80, log: true, basis: "ng/µL dsDNA for half polymerase inhibition" },
  dimerEps: { lo: 1e-10, hi: 1e-8, log: true, basis: "per-cycle dimer seeding factor" },
  dimerSetupEps: { lo: 1e-9, hi: 1e-7, log: true, basis: "set-up dimer seeding factor (no hot start)" },
  competitionScale: { lo: 0.1, hi: 1, log: true, basis: "product re-annealing strength (calibrated 0.5)" },
  enzymeExcessK: { lo: 0.01, hi: 0.2, log: true, basis: "enzyme excess under inhibitors" },
  rampCPerS: { lo: 1.5, hi: 6, log: true, basis: "°C/s block ramp" },
};
const KEYS = Object.keys(RANGES) as (keyof ModelParams)[];
const fromUnit = (k: keyof ModelParams, u: number) => {
  const r = RANGES[k];
  return r.log
    ? 10 ** (Math.log10(r.lo) + u * (Math.log10(r.hi) - Math.log10(r.lo)))
    : r.lo + u * (r.hi - r.lo);
};

// ---- Scenarios ---------------------------------------------------------------
const ex = EXAMPLES[0]!; // ACTB, PrimerBank primers
const qpcrBase: SimulationInput = {
  template: ex.template,
  forward: ex.forward,
  reverse: ex.reverse,
  circular: false,
  templateAmount: 1e4,
  templateUnit: "copies",
  protocol: { ...QPCR_PRESET.protocol },
  volumeUl: QPCR_PRESET.volumeUl,
  primerUm: QPCR_PRESET.primerUm,
  dntpUm: 200,
  mgMm: 3,
  monovalentMm: 50,
  polymeraseId: "taq",
  hotStart: true,
  units: 0.5,
};
const kin = (inp: SimulationInput) => simulate(inp).kineticsInput!;
const withCopies = (k: KineticsInput, n: number): KineticsInput => ({
  ...k,
  templateCopies: n,
  amplicons: k.amplicons.map((a) =>
    a.kind === "target" ? { ...a, templateCopies: n } : a,
  ),
});
const qpcrK = kin(qpcrBase);
const stressK = kin({ ...qpcrBase, protocol: { ...qpcrBase.protocol, annealC: 68, extendC: 68 } });
// three-step protocol at low Mg2+ (ramp, Mg2+ and dNTP terms act)
const lowMgK = kin({
  ...qpcrBase,
  protocol: { ...DEFAULT_PROTOCOL, cycles: 40, annealC: 58, extendC: 72 },
  mgMm: 1.0,
});
const inhibK = kin({ ...qpcrBase, inhibitorActivity: 0.2 });
// dNTP-limited end-point reaction (20 µM each dNTP, 35 cycles)
const lowDntpK = kin({ ...qpcrBase, dntpUm: 20, protocol: { ...DEFAULT_PROTOCOL, cycles: 35 } });
const endK = kin({
  ...qpcrBase,
  protocol: { ...DEFAULT_PROTOCOL, cycles: 30 },
  volumeUl: 50,
  primerUm: 0.5,
  mgMm: 1.5,
  units: 1.25,
  hotStart: false,
});
const dimerK = kin({
  ...qpcrBase,
  forward: "ACGTACGTAAACCCGGGTTT",
  reverse: "TTTAAACCCGGGTTTACGTA",
  templateAmount: 0,
  hotStart: false,
});
const CQ_MISSING = 41;
let censored = 0;
let evaluations = 0;
const targetIdx = (k: KineticsInput) =>
  k.amplicons.findIndex((a) => a.kind === "target");
const cq = (k: KineticsInput) => {
  evaluations++;
  const c = simulateAmplification(k).ct;
  if (c == null) censored++;
  return c ?? CQ_MISSING;
};

export const OUTPUTS = {
  cq: { label: "Cq, 10⁴ copies (qPCR, Ta 60 °C)", unit: "cycles", f: () => cq(qpcrK) },
  efficiency: {
    label: "Early efficiency, target",
    unit: "%",
    f: () => {
      const r = simulateAmplification(qpcrK);
      const t = r.amplicons[targetIdx(qpcrK)]!;
      return 100 * t.earlyEfficiency;
    },
  },
  slopeE: {
    label: "Standard-curve efficiency, 10⁶–10² copies",
    unit: "%",
    f: () => {
      const xs = [6, 5, 4, 3, 2];
      const ys = xs.map((x) => cq(withCopies(qpcrK, 10 ** x)));
      const mx = xs.reduce((a, b) => a + b) / xs.length;
      const my = ys.reduce((a, b) => a + b) / ys.length;
      const m =
        xs.reduce((s, x, i) => s + (x - mx) * (ys[i]! - my), 0) /
        xs.reduce((s, x) => s + (x - mx) ** 2, 0);
      return 100 * (10 ** (-1 / m) - 1);
    },
  },
  cqStress: { label: "Cq, 10⁴ copies, Ta 68 °C (above primer Tm)", unit: "cycles", f: () => cq(stressK) },
  dCqTa: { label: "ΔCq, Ta 68 °C vs 60 °C", unit: "cycles", f: () => cq(stressK) - cq(qpcrK) },
  cqLowMg: { label: "Cq, 1.0 mM Mg²⁺, three-step 58/72 °C", unit: "cycles", f: () => cq(lowMgK) },
  cqLowDntp: { label: "Cq, 20 µM each dNTP, three-step", unit: "cycles", f: () => cq(lowDntpK) },
  dCqInhib: { label: "ΔCq, inhibitor leaving 20 % activity", unit: "cycles", f: () => cq(inhibK) - cq(qpcrK) },
  yield: {
    label: "End-point yield, 30 cycles (50 µL)",
    unit: "ng/µL",
    f: () => {
      const r = simulateAmplification(endK);
      const t = r.amplicons[targetIdx(endK)]!;
      return t.massNg / 50;
    },
  },
  dimerNtc: { label: "Primer-dimer NTC Cq (no hot start)", unit: "cycles", f: () => cq(dimerK) },
} as const;
type OutKey = keyof typeof OUTPUTS;
const OUT_KEYS = Object.keys(OUTPUTS) as OutKey[];

const evalAt = (p: Partial<ModelParams>) =>
  withParams(p, () => Object.fromEntries(OUT_KEYS.map((o) => [o, OUTPUTS[o].f()])) as Record<OutKey, number>);

export function run(r = 30, levels = 4, seed = 1991) {
  const rnd = mulberry32(seed);
  const delta = levels / (2 * (levels - 1));
  const base = evalAt({});
  // one-at-a-time swings
  const oat = KEYS.map((k) => {
    const lo = evalAt({ [k]: RANGES[k].lo });
    const hi = evalAt({ [k]: RANGES[k].hi });
    return { param: k, ...RANGES[k], default: DEFAULT_PARAMS[k], lo: lo, hi: hi, loVal: RANGES[k].lo, hiVal: RANGES[k].hi };
  });
  // Morris trajectories
  const ee: Record<string, Record<OutKey, number[]>> = {};
  KEYS.forEach((k) => (ee[k] = Object.fromEntries(OUT_KEYS.map((o) => [o, []])) as never));
  const gridStarts = Array.from({ length: levels / 2 }, (_, i) => i / (levels - 1));
  for (let t = 0; t < r; t++) {
    let u = KEYS.map(() => gridStarts[Math.floor(rnd() * gridStarts.length)]!);
    const order = [...KEYS.keys()].sort(() => rnd() - 0.5);
    const toParams = (uu: number[]) => Object.fromEntries(KEYS.map((k, i) => [k, fromUnit(k, uu[i]!)])) as Partial<ModelParams>;
    let y = evalAt(toParams(u));
    for (const i of order) {
      const up = u[i]! + delta <= 1 + 1e-9;
      const u2 = [...u];
      u2[i] = up ? u[i]! + delta : u[i]! - delta;
      const y2 = evalAt(toParams(u2));
      for (const o of OUT_KEYS) ee[KEYS[i]!]![o].push(((y2[o] - y[o]) / delta) * (up ? 1 : -1));
      u = u2;
      y = y2;
    }
  }
  const morris = KEYS.map((k) => ({
    param: k,
    ...Object.fromEntries(
      OUT_KEYS.map((o) => {
        const v = ee[k]![o];
        const m = v.reduce((a, b) => a + b, 0) / v.length;
        const muStar = v.reduce((a, b) => a + Math.abs(b), 0) / v.length;
        const sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / (v.length - 1));
        return [o, { mu: m, muStar, sigma: sd }];
      }),
    ),
  }));
  return {
    method: `Morris, r = ${r} trajectories, ${levels} levels, Δ = ${delta.toFixed(3)}; seed ${seed}`,
    outputs: Object.fromEntries(OUT_KEYS.map((o) => [o, { label: OUTPUTS[o].label, unit: OUTPUTS[o].unit }])),
    cqMissing: CQ_MISSING,
    /** Cq evaluations that never crossed the threshold (set to cqMissing) */
    censored: { count: censored, of: evaluations },
    base,
    oat,
    morris,
  };
}

{
  const t0 = Date.now();
  const res = run(Number(process.env.R ?? 30));
  writeFileSync("data/sensitivity.json", JSON.stringify(res, null, 1) + "\n");
  console.log(`wrote data/sensitivity.json in ${((Date.now() - t0) / 1000).toFixed(0)} s`);
}
