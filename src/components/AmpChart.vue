<template>
  <div class="amp-chart flex flex-col gap-3">
    <div class="flex flex-wrap items-center justify-between gap-3">
      <ul
        class="m-0 flex list-none flex-wrap gap-x-4 gap-y-1 p-0 text-[13px]"
        aria-label="Legend"
      >
        <li v-for="s in series" :key="s.key" class="flex items-center gap-2">
          <svg width="18" height="8" aria-hidden="true">
            <line
              x1="1"
              x2="17"
              y1="4"
              y2="4"
              :stroke="s.color"
              stroke-width="2"
              stroke-linecap="round"
              :stroke-dasharray="s.dash"
            />
          </svg>
          <span class="text-body">{{ s.label }}</span>
        </li>
      </ul>
      <div class="toggle-group" role="group" aria-label="Y axis scale">
        <button type="button" :aria-pressed="!log" @click="log = false">
          Linear
        </button>
        <button type="button" :aria-pressed="log" @click="log = true">
          Log
        </button>
      </div>
    </div>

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
        <!-- grid & axes -->
        <g class="axis">
          <line
            v-for="t in yTicks"
            :key="`g${t.v}`"
            :x1="M.l"
            :x2="W - M.r"
            :y1="t.y"
            :y2="t.y"
            class="gridline"
          />
          <text
            v-for="t in yTicks"
            :key="`t${t.v}`"
            :x="M.l - 8"
            :y="t.y"
            text-anchor="end"
            dominant-baseline="middle"
          >
            {{ t.label }}
          </text>
          <text
            v-for="t in xTicks"
            :key="`x${t}`"
            :x="x(t)"
            :y="H - M.b + 18"
            text-anchor="middle"
          >
            {{ t }}
          </text>
          <line
            :x1="M.l"
            :x2="W - M.r"
            :y1="H - M.b"
            :y2="H - M.b"
            class="baseline"
          />
          <text :x="(M.l + W - M.r) / 2" :y="H - 4" text-anchor="middle">
            Cycle
          </text>
          <text :x="12" :y="M.t - 12" text-anchor="start">
            {{ yLabel ?? "dsDNA product, ng/µL" }}
          </text>
        </g>

        <!-- threshold -->
        <line
          :x1="M.l"
          :x2="W - M.r"
          :y1="y(threshold)"
          :y2="y(threshold)"
          class="threshold"
        />
        <text
          :x="W - M.r"
          :y="y(threshold) - 6"
          text-anchor="end"
          class="axis-label"
        >
          threshold
        </text>

        <!-- series -->
        <path
          v-for="s in series"
          :key="s.key"
          :d="s.path"
          fill="none"
          :stroke="s.color"
          stroke-width="2"
          stroke-linejoin="round"
          stroke-linecap="round"
          :stroke-dasharray="s.dash"
        />

        <!-- Ct marker -->
        <g v-if="ct != null">
          <line
            :x1="x(ct)"
            :x2="x(ct)"
            :y1="y(threshold)"
            :y2="H - M.b"
            class="ct-line"
          />
          <circle :cx="x(ct)" :cy="y(threshold)" r="4" class="ct-dot" />
          <text :x="x(ct) + 8" :y="y(threshold) + 16" class="ct-label">
            {{ ctLabel ?? "Ct" }} {{ ct.toFixed(1) }}
          </text>
        </g>

        <!-- crosshair -->
        <g v-if="hover != null">
          <line
            :x1="x(hover)"
            :x2="x(hover)"
            :y1="M.t"
            :y2="H - M.b"
            class="crosshair"
          />
          <circle
            v-for="s in series"
            :key="`h${s.key}`"
            :cx="x(hover)"
            :cy="y(s.values[hover]!)"
            r="4"
            :fill="s.color"
            class="hover-dot"
          />
        </g>
      </svg>

      <div
        v-if="hover != null"
        class="tooltip glass-strong"
        :style="{
          left: `${Math.min(x(hover) + 12, W - 190)}px`,
          top: `${M.t}px`,
        }"
      >
        <div class="mono text-muted text-[12px]">Cycle {{ hover }}</div>
        <div
          v-for="s in series"
          :key="`tt${s.key}`"
          class="flex items-baseline justify-between gap-4"
        >
          <span class="flex items-center gap-1.5 text-[12.5px]">
            <svg width="10" height="4" aria-hidden="true">
              <line
                x1="0"
                x2="10"
                y1="2"
                y2="2"
                :stroke="s.color"
                stroke-width="2"
                :stroke-dasharray="s.dash"
              />
            </svg>
            {{ s.label }}
          </span>
          <strong class="mono text-[12.5px] font-medium">{{
            fmt(s.values[hover]!)
          }}</strong>
        </div>
      </div>
    </div>
  </div>
</template>

<script setup lang="ts">
export interface ChartSeries {
  key: string;
  label: string;
  /** CSS colour (a var() is fine) */
  color: string;
  dash?: string;
  /** One value per cycle, starting at cycle 0, ng/µL */
  values: number[];
}

const props = defineProps<{
  data: ChartSeries[];
  threshold: number;
  ct: number | null;
  ariaLabel?: string;
  yLabel?: string;
  ctLabel?: string;
  unit?: string;
  /** Lowest value shown on the log axis */
  logFloor?: number;
}>();

const log = ref(true);
const hover = ref<number | null>(null);
const wrap = ref<HTMLDivElement>();
const W = ref(640);
const H = 300;
const M = { l: 56, r: 16, t: 34, b: 40 };

let ro: ResizeObserver | undefined;
onMounted(() => {
  ro = new ResizeObserver(
    ([e]) => (W.value = Math.max(280, Math.floor(e!.contentRect.width))),
  );
  ro.observe(wrap.value!);
});
onBeforeUnmount(() => ro?.disconnect());

const nCycles = computed(() =>
  Math.max(1, (props.data[0]?.values.length ?? 1) - 1),
);
const LOG_FLOOR = computed(() => props.logFloor ?? 1e-4);
const yMax = computed(() => {
  const m = Math.max(
    props.threshold * 2,
    ...props.data.flatMap((s) => s.values),
  );
  return log.value ? 10 ** Math.ceil(Math.log10(m)) : niceCeil(m * 1.08);
});

function niceCeil(v: number) {
  const p = 10 ** Math.floor(Math.log10(v));
  const n = v / p;
  return (n <= 1 ? 1 : n <= 2 ? 2 : n <= 5 ? 5 : 10) * p;
}

const x = (c: number) => M.l + (c / nCycles.value) * (W.value - M.l - M.r);
const y = (v: number) => {
  const top = M.t;
  const bottom = H - M.b;
  if (log.value) {
    const lo = Math.log10(LOG_FLOOR.value);
    const hi = Math.log10(yMax.value);
    const t = (Math.log10(Math.max(v, LOG_FLOOR.value)) - lo) / (hi - lo);
    return bottom - t * (bottom - top);
  }
  return bottom - (v / yMax.value) * (bottom - top);
};

const yTicks = computed(() => {
  if (log.value) {
    const out = [];
    for (
      let e = Math.log10(LOG_FLOOR.value);
      e <= Math.log10(yMax.value);
      e++
    ) {
      const v = 10 ** e;
      out.push({ v, y: y(v), label: e === 0 ? "1" : `10${sup(e)}` });
    }
    return out;
  }
  return [0, 0.25, 0.5, 0.75, 1].map((f) => {
    const v = f * yMax.value;
    return { v, y: y(v), label: +v.toPrecision(3) + "" };
  });
});
const xTicks = computed(() => {
  const step = nCycles.value > 30 ? 10 : 5;
  const out = [];
  for (let c = 0; c <= nCycles.value; c += step) out.push(c);
  return out;
});

function sup(n: number) {
  const map: Record<string, string> = {
    "-": "⁻",
    0: "⁰",
    1: "¹",
    2: "²",
    3: "³",
    4: "⁴",
    5: "⁵",
    6: "⁶",
    7: "⁷",
    8: "⁸",
    9: "⁹",
  };
  return String(n)
    .split("")
    .map((ch) => map[ch] ?? ch)
    .join("");
}

const series = computed(() =>
  props.data.map((s) => ({
    ...s,
    path: s.values
      .map((v, i) => `${i ? "L" : "M"}${x(i).toFixed(1)},${y(v).toFixed(1)}`)
      .join(""),
  })),
);

function onMove(e: PointerEvent) {
  const rect = (e.currentTarget as SVGElement).getBoundingClientRect();
  const px = e.clientX - rect.left;
  const c = Math.round(((px - M.l) / (W.value - M.l - M.r)) * nCycles.value);
  hover.value = c >= 0 && c <= nCycles.value ? c : null;
}

function fmt(v: number) {
  if (v === 0) return "0";
  if (v >= 0.01) return `${+v.toPrecision(3)} ${props.unit ?? "ng/µL"}`;
  return `${v.toExponential(1)} ${props.unit ?? "ng/µL"}`;
}
</script>

<style scoped>
.axis text,
.axis-label {
  font-family: var(--font-mono);
  font-size: 11px;
  fill: var(--muted);
}
.gridline {
  stroke: var(--line);
  stroke-width: 1;
}
.baseline {
  stroke: var(--line-strong);
  stroke-opacity: 0.35;
}
.threshold {
  stroke: var(--muted);
  stroke-width: 1;
  stroke-dasharray: 4 4;
}
.ct-line {
  stroke: var(--muted);
  stroke-dasharray: 2 3;
}
.ct-dot {
  fill: var(--ink);
  stroke: var(--bg);
  stroke-width: 2;
}
.ct-label {
  font-family: var(--font-mono);
  font-size: 12px;
  fill: var(--ink);
}
.crosshair {
  stroke: var(--ink);
  stroke-opacity: 0.35;
}
.hover-dot {
  stroke: var(--bg);
  stroke-width: 2;
}
.tooltip {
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
.toggle-group {
  display: inline-flex;
  border: 1px solid var(--line);
  border-radius: 999px;
  padding: 2px;
}
.toggle-group button {
  font: inherit;
  font-family: var(--font-mono);
  font-size: 12px;
  padding: 4px 12px;
  border-radius: 999px;
  border: 0;
  background: transparent;
  color: var(--muted);
  cursor: pointer;
}
.toggle-group button[aria-pressed="true"] {
  background: var(--chip-on);
  color: var(--ink);
}
</style>
