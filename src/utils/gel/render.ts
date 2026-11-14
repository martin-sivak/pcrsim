// =============================================================================
// Generic electrophoresis gel renderer (canvas 2D).
//
// Knows nothing about PCR: lanes hold bands with a size (bp, kDa, …) and an
// amount (ng, µg, …). The caller supplies
//   - migration(size) → fraction of the run length travelled (0 = well)
//   - intensity(amount) → peak band brightness 0–1 (staining response)
// so the same renderer can draw agarose DNA gels and SDS-PAGE / Western
// blots. Rendering is a float buffer composited to ImageData, so it also
// runs in an OffscreenCanvas or a worker.
//
// Visual effects (cosmetic, not quantitative):
// - diffusion: band σ grows with √(distance travelled)
// - overloading: heavy bands get wider and trail upwards
// - smile: outer lanes run slightly shorter (the centre of a gel runs warmer)
//   and each band curves at its edges
// - grain: deterministic noise so the image looks photographed
// =============================================================================

export interface GelBand {
  size: number;
  amount: number;
  /** Extra vertical spread (e.g. smears of primers or heterogeneous products), 0–1 */
  smear?: number;
}

export interface GelLane {
  label: string;
  bands: GelBand[];
  /** Annotate band sizes on this lane (usually the ladder) */
  annotate?: boolean;
}

export interface GelTheme {
  background: [number, number, number];
  band: [number, number, number];
  well: [number, number, number];
  text: string;
}

export const GEL_THEMES: Record<"uv" | "inverted", GelTheme> = {
  // Typical gel-doc image: dark gel, bright fluorescent bands
  uv: {
    background: [14, 16, 18],
    band: [236, 240, 236],
    well: [4, 5, 6],
    text: "#c2c8c9",
  },
  // Inverted greyscale, as often printed in papers
  inverted: {
    background: [246, 246, 242],
    band: [22, 24, 26],
    well: [200, 200, 196],
    text: "#3a3f42",
  },
};

export interface GelOptions {
  /** CSS pixel size of the drawing */
  width: number;
  height: number;
  /** Device pixel ratio for crisp output */
  dpr?: number;
  migration: (size: number) => number;
  intensity: (amount: number) => number;
  theme?: GelTheme;
  /** Strength of the smile effect, 0–1 (default 0.35) */
  smile?: number;
  /** Base band half-thickness in CSS px (default 2.2) */
  bandSigma?: number;
  /** Label font, e.g. "11px 'Geist Mono', monospace" */
  font?: string;
  /** Format band sizes in annotations */
  formatSize?: (size: number) => string;
  /** Seed for the grain noise */
  seed?: number;
}

export interface GelLayout {
  laneX: number[];
  laneWidth: number;
  top: number;
  runLength: number;
  /** y (CSS px) of each band, per lane; null if the band ran off the gel */
  bandY: (number | null)[][];
}

const MARGIN_LEFT = 52;
const MARGIN_RIGHT = 12;
const MARGIN_TOP = 34;
const MARGIN_BOTTOM = 14;

function mulberry32(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Compute lane and band positions without drawing */
export function layoutGel(lanes: GelLane[], o: GelOptions): GelLayout {
  const inner = o.width - MARGIN_LEFT - MARGIN_RIGHT;
  const pitch = inner / Math.max(lanes.length, 1);
  const laneWidth = Math.min(pitch * 0.72, 46);
  const laneX = lanes.map((_, i) => MARGIN_LEFT + pitch * (i + 0.5));
  const top = MARGIN_TOP + 8;
  const runLength = o.height - top - MARGIN_BOTTOM;
  const smile = o.smile ?? 0.35;
  const bandY = lanes.map((lane, i) => {
    // outer lanes run up to ~4 % shorter
    const off = lanes.length > 1 ? (i / (lanes.length - 1)) * 2 - 1 : 0;
    const laneFactor = 1 - 0.04 * smile * off * off;
    return lane.bands.map((b) => {
      const d = o.migration(b.size) * laneFactor;
      return d >= 0 && d <= 1 ? top + d * runLength : null;
    });
  });
  return { laneX, laneWidth, top, runLength, bandY };
}

export function renderGel(
  ctx: CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D,
  lanes: GelLane[],
  o: GelOptions,
): GelLayout {
  const dpr = o.dpr ?? 1;
  const theme = o.theme ?? GEL_THEMES.uv;
  const W = Math.round(o.width * dpr);
  const H = Math.round(o.height * dpr);
  const layout = layoutGel(lanes, o);
  const sigma0 = (o.bandSigma ?? 2.2) * dpr;
  const smile = o.smile ?? 0.35;
  const buf = new Float32Array(W * H);

  // ---- Bands -------------------------------------------------------------------
  lanes.forEach((lane, li) => {
    const cx = layout.laneX[li]! * dpr;
    const half = (layout.laneWidth / 2) * dpr;
    lane.bands.forEach((band, bi) => {
      const yC = layout.bandY[li]![bi];
      if (yC == null || band.amount <= 0) return;
      const peak = Math.min(1, o.intensity(band.amount));
      if (peak < 0.004) return;
      const y0 = yC * dpr;
      const travelled = (y0 - layout.top * dpr) / (layout.runLength * dpr);
      // diffusion with distance, plus broadening of overloaded bands
      const overload = Math.max(0, o.intensity(band.amount * 0.25) - 0.5);
      const sigma =
        sigma0 *
          (1 + 0.9 * Math.sqrt(Math.max(travelled, 0)) + 1.6 * overload) +
        (band.smear ?? 0) * 18 * dpr;
      const tail = sigma * (1 + 3 * overload); // overloaded bands trail upwards
      const yMin = Math.max(0, Math.floor(y0 - 4 * tail));
      const yMax = Math.min(H - 1, Math.ceil(y0 + 4 * sigma));
      const xMin = Math.max(0, Math.floor(cx - half - 3 * dpr));
      const xMax = Math.min(W - 1, Math.ceil(cx + half + 3 * dpr));
      const curve = 2.2 * smile * dpr; // band edges curve up by this many px
      for (let x = xMin; x <= xMax; x++) {
        const u = (x - cx) / half; // −1 … 1 across the lane
        // soft lane edges (super-Gaussian)
        const across = Math.exp(-Math.pow(Math.abs(u), 6) * 0.7);
        if (across < 0.01) continue;
        const yc = y0 - curve * u * u;
        for (let y = yMin; y <= yMax; y++) {
          const dy = y - yc;
          const s = dy < 0 ? tail : sigma;
          const v = peak * across * Math.exp(-(dy * dy) / (2 * s * s));
          if (v > 0.002) buf[y * W + x] += v;
        }
      }
    });
  });

  // ---- Composite -------------------------------------------------------------
  const img = ctx.createImageData(W, H);
  const rnd = mulberry32(o.seed ?? 42);
  const [br, bg, bb] = theme.background;
  const [fr, fg, fb] = theme.band;
  const wellTop = (MARGIN_TOP - 2) * dpr;
  const wellBottom = (MARGIN_TOP + 4) * dpr;
  for (let y = 0; y < H; y++) {
    // faint vertical gradient, like uneven illumination
    const shade = 1 - 0.08 * Math.abs(y / H - 0.45);
    for (let x = 0; x < W; x++) {
      const i = y * W + x;
      const grain = (rnd() - 0.5) * 0.035;
      const v = Math.min(1, 1 - Math.exp(-buf[i]! * 1.6)) + grain * 0.6;
      let t = Math.max(0, Math.min(1, v));
      // background haze around bright regions
      t = t * shade;
      let r = br + (fr - br) * t;
      let g = bg + (fg - bg) * t;
      let b = bb + (fb - bb) * t;
      if (x > MARGIN_LEFT * dpr - 6 * dpr && y >= wellTop && y <= wellBottom) {
        // wells
        const li = layout.laneX.findIndex(
          (lx) => Math.abs(x - lx * dpr) <= (layout.laneWidth / 2) * dpr,
        );
        if (li >= 0) {
          [r, g, b] = theme.well;
        }
      }
      const k = i * 4;
      img.data[k] = r + grain * 40;
      img.data[k + 1] = g + grain * 40;
      img.data[k + 2] = b + grain * 40;
      img.data[k + 3] = 255;
    }
  }
  ctx.putImageData(img, 0, 0);

  // ---- Labels ----------------------------------------------------------------
  ctx.save();
  ctx.scale(dpr, dpr);
  ctx.font = o.font ?? "11px ui-monospace, monospace";
  ctx.fillStyle = theme.text;
  ctx.textAlign = "center";
  ctx.textBaseline = "alphabetic";
  lanes.forEach((lane, i) => {
    ctx.fillText(
      lane.label,
      layout.laneX[i]!,
      MARGIN_TOP - 12,
      Math.max(layout.laneWidth + 8, 30),
    );
  });
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  const fmt = o.formatSize ?? ((s: number) => String(s));
  const annotated = lanes.findIndex((l) => l.annotate);
  if (annotated >= 0) {
    let lastY = -Infinity;
    lanes[annotated]!.bands.forEach((b, bi) => {
      const y = layout.bandY[annotated]![bi];
      if (y == null || Math.abs(y - lastY) < 10) return;
      ctx.fillText(fmt(b.size), MARGIN_LEFT - 8, y);
      lastY = y;
    });
  }
  ctx.restore();
  return layout;
}
