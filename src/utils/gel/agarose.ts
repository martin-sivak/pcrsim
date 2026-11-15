// =============================================================================
// DNA migration in agarose gels and DNA ladders.
//
// Mobility is roughly linear in log(size) inside a gel's resolving range
// (Helling, Goodman & Boyer 1974 J Virol 14:1235) and compresses at both ends
// (small fragments bunch near the dye front, large ones near the well). We
// model distance travelled as a logistic function of log10(bp) whose 25–75 %
// window spans the resolving range for the chosen agarose percentage. The
// tabulated ranges are where separation is best, not where it stops, so the
// tails are kept gentle: on a 1 % gel 100 and 200 bp still separate clearly.
// Resolving ranges: Sambrook & Russell, Molecular Cloning (3rd ed., 2001),
// "Range of separation of linear DNA in agarose gels". This is a
// phenomenological fit for display, not a model of reptation.
// =============================================================================

/** [agarose %, smallest bp, largest bp] efficiently separated */
const RANGES: [number, number, number][] = [
  [0.3, 5000, 60000],
  [0.6, 1000, 20000],
  [0.7, 800, 10000],
  [0.9, 500, 7000],
  [1.2, 400, 6000],
  [1.5, 200, 3000],
  [2.0, 100, 2000],
];

/** Resolving range for an agarose percentage (log-interpolated), bp */
export function resolvingRange(percent: number): [number, number] {
  const p = Math.min(Math.max(percent, RANGES[0]![0]), RANGES.at(-1)![0]);
  for (let i = 1; i < RANGES.length; i++) {
    const [p1, lo1, hi1] = RANGES[i]!;
    const [p0, lo0, hi0] = RANGES[i - 1]!;
    if (p <= p1) {
      const t = (p - p0) / (p1 - p0);
      const lerp = (a: number, b: number) =>
        Math.exp(Math.log(a) + t * (Math.log(b) - Math.log(a)));
      return [lerp(lo0, lo1), lerp(hi0, hi1)];
    }
  }
  return [RANGES.at(-1)![1], RANGES.at(-1)![2]];
}

/**
 * Migration function for the gel renderer: fraction of the run travelled.
 * `run` scales how far the dye front got (1 = bottom of the gel).
 */
export function agaroseMigration(percent: number, run = 0.92) {
  const [lo, hi] = resolvingRange(percent);
  const a = Math.log10(lo);
  const b = Math.log10(hi);
  const mid = (a + b) / 2;
  // logistic: 0.75 at the small end of the range, 0.25 at the large end
  const k = (2 * Math.log(0.75 / 0.25)) / (b - a);
  return (bp: number) => run / (1 + Math.exp(k * (Math.log10(bp) - mid)));
}

/**
 * Ethidium bromide / SYBR staining response for the renderer: brightness
 * proportional to mass at low load, saturating at high load. Bands of
 * ~1–2 ng are at the edge of visibility; ≳ 100 ng saturate (typical
 * gel-doc behaviour; ASSUMED constants).
 */
export function dnaStainIntensity(ng: number): number {
  return 1 - Math.exp(-ng / 40);
}

export interface Ladder {
  id: string;
  label: string;
  /** [bp, ng per band] at the recommended load (loaded as such, whatever the sample volume) */
  bands: [number, number][];
}

/** Generic ladders (common band patterns; not a specific commercial product) */
export const LADDERS: Ladder[] = [
  {
    id: "100bp",
    label: "100 bp ladder",
    bands: [
      [100, 40],
      [200, 40],
      [300, 40],
      [400, 40],
      [500, 100],
      [600, 40],
      [700, 40],
      [800, 40],
      [900, 40],
      [1000, 80],
      [1200, 40],
      [1500, 40],
      [2000, 40],
      [3000, 40],
    ],
  },
  {
    id: "1kb",
    label: "1 kb ladder",
    bands: [
      [250, 30],
      [500, 30],
      [750, 30],
      [1000, 30],
      [1500, 30],
      [2000, 30],
      [2500, 30],
      [3000, 80],
      [4000, 30],
      [5000, 30],
      [6000, 30],
      [8000, 30],
      [10000, 30],
    ],
  },
  {
    id: "50bp",
    label: "50 bp ladder",
    bands: [
      [50, 40],
      [100, 40],
      [150, 40],
      [200, 40],
      [250, 40],
      [300, 80],
      [350, 40],
      [400, 40],
      [450, 40],
      [500, 40],
      [600, 40],
      [700, 40],
      [800, 40],
      [1000, 40],
    ],
  },
];

export const formatBp = (bp: number) =>
  bp >= 1000 ? `${+(bp / 1000).toFixed(1)} kb` : `${bp}`;
