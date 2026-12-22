// The PCR simulator's own output for a tenfold dilution series, used by the
// home-page figure (components/PcrDilutionFigure.vue). Shared with the drift
// test in tests/pcr/figure.test.ts, which fails the build if the committed
// data/pcr-figure.json no longer matches the engine.
import { runAll } from "../../utils/pcr/run";
import { EXAMPLES } from "../../utils/pcr/examples";
import { QPCR_PRESET, type SimulationInput } from "../../utils/pcr/simulate";
import { POLYMERASES } from "../../utils/pcr/kinetics";

export const LEVELS = [1e7, 1e6, 1e5, 1e4, 1e3, 1e2];

export function dilutionFigure() {
  const ex = EXAMPLES[0]!; // Human ACTB cDNA, NM_001101.5, PrimerBank primers
  const taq = POLYMERASES.find((p) => p.id === "taq")!;
  // Same inputs as the PCRsim page: form defaults + the qPCR preset
  const base: Omit<SimulationInput, "templateAmount"> = {
    template: ex.template,
    forward: ex.forward,
    reverse: ex.reverse,
    circular: false,
    templateUnit: "copies",
    protocol: { ...QPCR_PRESET.protocol },
    volumeUl: QPCR_PRESET.volumeUl,
    primerUm: QPCR_PRESET.primerUm,
    dntpUm: 200,
    mgMm: 1.5,
    monovalentMm: 50,
    polymeraseId: "taq",
    hotStart: false,
    units: +((taq.defaultUnitsPer50Ul * QPCR_PRESET.volumeUl) / 50).toFixed(2),
    dmsoPct: 0,
    extraPairs: [],
    rt: null,
  };
  let threshold = 0;
  const series = LEVELS.map((copies) => {
    const r = runAll({
      input: { ...base, templateAmount: copies },
      replicates: 0,
      qpcr: { chemistry: "sybr" },
    });
    if (r.main.errors.length || !r.qpcr || r.qpcr.cq == null)
      throw new Error(`figure run failed at ${copies} copies`);
    threshold = r.qpcr.threshold;
    return {
      copies,
      cq: +r.qpcr.cq.toFixed(3),
      signal: r.qpcr.signal.map((v) => +v.toFixed(4)),
    };
  });
  return {
    example: ex.id,
    cycles: QPCR_PRESET.protocol.cycles,
    threshold,
    series,
  };
}
