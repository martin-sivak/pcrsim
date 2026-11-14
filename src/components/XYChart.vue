<template>
  <div class="flex flex-col gap-3">
    <ul
      v-if="series.length > 1"
      class="m-0 flex list-none flex-wrap gap-x-4 gap-y-1 p-0 text-[13px]"
      aria-label="Legend"
    >
      <li v-for="s in series" :key="s.key" class="flex items-center gap-2">
        <svg width="18" height="10" aria-hidden="true">
          <line
            v-if="s.kind !== 'points'"
            x1="1"
            x2="17"
            y1="5"
            y2="5"
            :stroke="s.color"
            stroke-width="2"
            stroke-linecap="round"
            :stroke-dasharray="s.dash"
          />
          <circle v-else cx="9" cy="5" r="4" :fill="s.color" />
        </svg>
        <span class="text-body">{{ s.label }}</span>
      </li>
    </ul>
    <div ref="wrap" class="relative w-full" @pointerleave="hover = null">
      <svg
        :width="W"
        :height="H"
        :viewBox="`0 0 ${W} ${H}`"
        class="block max-w-full touch-pan-y"
        role="img"
        :aria-label="ariaLabel"
        @pointermove="onMove"
        @pointerdown="onMove"
      >
        <g class="axis">
          <line
            v-for="t in yTicks"
            :key="`g${t}`"
            :x1="M.l"
            :x2="W - M.r"
            :y1="y(t)"
            :y2="y(t)"
            class="gridline"
          />
          <text
            v-for="t in yTicks"
            :key="`t${t}`"
            :x="M.l - 8"
            :y="y(t)"
            text-anchor="end"
            dominant-baseline="middle"
          >
            {{ fmtTick(t) }}
          </text>
          <text
            v-for="t in xTicks"
            :key="`x${t}`"
            :x="x(t)"
            :y="H - M.b + 18"
            text-anchor="middle"
          >
            {{ xTickFormat ? xTickFormat(t) : fmtTick(t) }}
          </text>
          <line
            :x1="M.l"
            :x2="W - M.r"
            :y1="H - M.b"
            :y2="H - M.b"
            class="baseline"
          />
          <text :x="(M.l + W - M.r) / 2" :y="H - 4" text-anchor="middle">
            {{ xLabel }}
          </text>
          <text :x="12" :y="M.t - 12" text-anchor="start">{{ yLabel }}</text>
        </g>

        <template v-for="s in series" :key="s.key">
          <path
            v-if="s.kind !== 'points'"
            :d="path(s.points)"
            fill="none"
            :stroke="s.color"
            stroke-width="2"
            stroke-linejoin="round"
            stroke-linecap="round"
            :stroke-dasharray="s.dash"
          />
          <template v-else>
            <circle
              v-for="(p, i) in s.points"
              :key="i"
              :cx="x(p[0])"
              :cy="y(p[1])"
              r="5"
              :fill="s.hollow?.[i] ? 'var(--bg)' : s.color"
              :stroke="s.color"
              stroke-width="2"
              class="pt"
            />
          </template>
        </template>

        <g v-for="(m, i) in markers" :key="`m${i}`">
          <line
            :x1="x(m.x)"
            :x2="x(m.x)"
            :y1="y(m.y)"
            :y2="H - M.b"
            class="marker"
          />
          <text
            :x="x(m.x)"
            :y="y(m.y) - 8"
            text-anchor="middle"
            class="marker-label"
          >
            {{ m.label }}
          </text>
        </g>

        <g v-if="hover">
          <line
            v-if="hover.kind === 'x'"
            :x1="x(hover.x)"
            :x2="x(hover.x)"
            :y1="M.t"
            :y2="H - M.b"
            class="crosshair"
          />
          <circle
            v-for="r in hover.rows"
            :key="r.key"
            :cx="x(r.x)"
            :cy="y(r.y)"
            r="4"
            :fill="r.color"
            class="hover-dot"
          />
        </g>
      </svg>
      <div
        v-if="hover"
        class="tip glass-strong"
        :style="{
          left: `${Math.min(x(hover.x) + 12, W - 200)}px`,
          top: `${M.t}px`,
        }"
      >
        <div class="mono text-muted text-[12px]">{{ hover.title }}</div>
        <div
          v-for="r in hover.rows"
          :key="r.key"
          class="flex items-baseline justify-between gap-4"
        >
          <span class="text-[12.5px]">{{ r.label }}</span>
          <strong class="mono text-[12.5px] font-medium">{{ r.value }}</strong>
        </div>
      </div>
    </div>
  </div>
</template>

<script setup lang="ts">
export interface XYSeries {
  key: string;
  label: string;
  color: string;
  dash?: string;
  kind?: "line" | "points";
  points: [number, number][];
  /** For point series: draw these points hollow (e.g. excluded from a fit) */
  hollow?: boolean[];
}

const props = defineProps<{
  series: XYSeries[];
  xLabel: string;
  yLabel: string;
  ariaLabel?: string;
  markers?: { x: number; y: number; label: string }[];
  xDomain?: [number, number];
  yDomain?: [number, number];
  formatX?: (v: number) => string;
  formatY?: (v: number) => string;
  xTickFormat?: (v: number) => string;
}>();

const wrap = ref<HTMLDivElement>();
const W = ref(640);
const H = 280;
const M = { l: 56, r: 16, t: 34, b: 40 };
let ro: ResizeObserver | undefined;
onMounted(() => {
  ro = new ResizeObserver(
    ([e]) => (W.value = Math.max(280, Math.floor(e!.contentRect.width))),
  );
  ro.observe(wrap.value!);
});
onBeforeUnmount(() => ro?.disconnect());

const all = computed(() => props.series.flatMap((s) => s.points));
const xDom = computed<[number, number]>(() => {
  if (props.xDomain) return props.xDomain;
  const xs = all.value.map((p) => p[0]);
  return xs.length ? [Math.min(...xs), Math.max(...xs)] : [0, 1];
});
const yDom = computed<[number, number]>(() => {
  if (props.yDomain) return props.yDomain;
  const ys = all.value.map((p) => p[1]);
  if (!ys.length) return [0, 1];
  const lo = Math.min(...ys);
  const hi = Math.max(...ys);
  const pad = (hi - lo || 1) * 0.08;
  return [lo - pad, hi + pad];
});
const x = (v: number) =>
  M.l +
  ((v - xDom.value[0]) / (xDom.value[1] - xDom.value[0] || 1)) *
    (W.value - M.l - M.r);
const y = (v: number) =>
  H -
  M.b -
  ((v - yDom.value[0]) / (yDom.value[1] - yDom.value[0] || 1)) *
    (H - M.t - M.b);

function niceTicks([lo, hi]: [number, number], n: number) {
  const span = hi - lo || 1;
  const raw = span / n;
  const p = 10 ** Math.floor(Math.log10(raw));
  const step =
    [1, 2, 5, 10].map((m) => m * p).find((s) => span / s <= n) ?? 10 * p;
  const out: number[] = [];
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step)
    out.push(+t.toPrecision(10));
  return out;
}
const xTicks = computed(() =>
  niceTicks(xDom.value, Math.max(3, Math.floor(W.value / 90))),
);
const yTicks = computed(() => niceTicks(yDom.value, 4));
const fmtTick = (v: number) =>
  Math.abs(v) >= 100 || Number.isInteger(v)
    ? String(Math.round(v * 100) / 100)
    : v.toPrecision(2);

// lines are clipped to the x domain (e.g. melt data computed beyond the axis)
const path = (pts: [number, number][]) =>
  pts
    .filter((p) => p[0] >= xDom.value[0] - 1e-9 && p[0] <= xDom.value[1] + 1e-9)
    .map(
      (p, i) => `${i ? "L" : "M"}${x(p[0]).toFixed(1)},${y(p[1]).toFixed(1)}`,
    )
    .join("");

interface HoverRow {
  key: string;
  label: string;
  value: string;
  color: string;
  x: number;
  y: number;
}
const hover = ref<{
  kind: "x" | "pt";
  x: number;
  title: string;
  rows: HoverRow[];
} | null>(null);
const fx = (v: number) => (props.formatX ? props.formatX(v) : v.toPrecision(4));
const fy = (v: number) => (props.formatY ? props.formatY(v) : v.toPrecision(3));

function onMove(e: PointerEvent) {
  const rect = (e.currentTarget as SVGElement).getBoundingClientRect();
  const px = e.clientX - rect.left;
  const py = e.clientY - rect.top;
  // nearest point of a scatter series, if close enough
  let best: { s: XYSeries; i: number; d: number } | null = null;
  for (const s of props.series) {
    if (s.kind !== "points") continue;
    s.points.forEach((p, i) => {
      const d = Math.hypot(x(p[0]) - px, y(p[1]) - py);
      if (d < 18 && (!best || d < best.d)) best = { s, i, d };
    });
  }
  if (best) {
    const { s, i } = best as { s: XYSeries; i: number };
    const p = s.points[i]!;
    hover.value = {
      kind: "pt",
      x: p[0],
      title: `${s.label}${s.hollow?.[i] ? " (excluded)" : ""}`,
      rows: [
        {
          key: "p",
          label: fx(p[0]),
          value: fy(p[1]),
          color: s.color,
          x: p[0],
          y: p[1],
        },
      ],
    };
    return;
  }
  const lines = props.series.filter(
    (s) => s.kind !== "points" && s.points.length,
  );
  if (!lines.length) return (hover.value = null);
  const xv =
    xDom.value[0] +
    ((px - M.l) / (W.value - M.l - M.r)) * (xDom.value[1] - xDom.value[0]);
  if (xv < xDom.value[0] || xv > xDom.value[1]) return (hover.value = null);
  const rows = lines.map((s) => {
    let j = 0;
    for (let k = 1; k < s.points.length; k++)
      if (Math.abs(s.points[k]![0] - xv) < Math.abs(s.points[j]![0] - xv))
        j = k;
    const p = s.points[j]!;
    return {
      key: s.key,
      label: s.label,
      value: fy(p[1]),
      color: s.color,
      x: p[0],
      y: p[1],
    };
  });
  hover.value = { kind: "x", x: rows[0]!.x, title: fx(rows[0]!.x), rows };
}
</script>

<style scoped>
.axis text,
.marker-label {
  font-family: var(--font-mono);
  font-size: 11px;
  fill: var(--muted);
}
.marker-label {
  fill: var(--ink);
}
.gridline {
  stroke: var(--line);
}
.baseline {
  stroke: var(--line-strong);
  stroke-opacity: 0.35;
}
.marker {
  stroke: var(--muted);
  stroke-dasharray: 2 3;
}
.crosshair {
  stroke: var(--ink);
  stroke-opacity: 0.35;
}
.hover-dot {
  stroke: var(--bg);
  stroke-width: 2;
}
.pt {
  stroke-width: 2;
}
.tip {
  position: absolute;
  pointer-events: none;
  min-width: 170px;
  padding: 10px 12px;
  border-radius: 12px;
  border: 1px solid var(--glass-border);
  box-shadow: 0 8px 24px -10px var(--shadow);
  display: flex;
  flex-direction: column;
  gap: 4px;
}
</style>
