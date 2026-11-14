<template>
  <div ref="wrap" class="relative w-full" @pointerleave="hover = null">
    <svg
      :width="W"
      :height="H"
      :viewBox="`0 0 ${W} ${H}`"
      class="block max-w-full"
      role="img"
      :aria-label="ariaLabel"
    >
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
        class="axis"
      >
        {{ t }}
      </text>
      <rect
        v-for="(b, i) in bins"
        :key="i"
        :x="x(b.from) + 1"
        :y="y(b.count)"
        :width="Math.max(1, x(b.to) - x(b.from) - 2)"
        :height="Math.max(0, H - M.b - y(b.count))"
        rx="2"
        class="bar"
        :class="{ on: hover === i }"
        tabindex="0"
        :aria-label="`Ct ${b.from.toFixed(1)}–${b.to.toFixed(1)}: ${b.count} replicates`"
        @pointerenter="hover = i"
        @focus="hover = i"
        @blur="hover = null"
      />
      <line
        :x1="M.l"
        :x2="W - M.r"
        :y1="H - M.b"
        :y2="H - M.b"
        class="baseline"
      />
      <text
        v-for="t in xTicks"
        :key="`x${t}`"
        :x="x(t)"
        :y="H - M.b + 16"
        text-anchor="middle"
        class="axis"
      >
        {{ t }}
      </text>
      <text
        :x="(M.l + W - M.r) / 2"
        :y="H - 2"
        text-anchor="middle"
        class="axis"
      >
        Ct
      </text>
      <g v-if="reference != null && reference >= lo && reference <= hi">
        <line
          :x1="x(reference)"
          :x2="x(reference)"
          :y1="M.t"
          :y2="H - M.b"
          class="ref"
        />
      </g>
    </svg>
    <div
      v-if="hover != null"
      class="tip glass-strong"
      :style="{
        left: `${Math.min(x(bins[hover]!.to) + 8, W - 150)}px`,
        top: '8px',
      }"
    >
      <strong class="mono text-[12.5px] font-medium"
        >{{ bins[hover]!.count }} replicates</strong
      >
      <span class="text-muted text-[12px]"
        >Ct {{ bins[hover]!.from.toFixed(1) }}–{{
          bins[hover]!.to.toFixed(1)
        }}</span
      >
    </div>
    <p v-if="undetected" class="text-muted m-0 mt-1 text-[13px]">
      {{ undetected }} replicate(s) not detected within {{ cycles }} cycles (not
      shown).
    </p>
  </div>
</template>

<script setup lang="ts">
const props = defineProps<{
  cts: (number | null)[];
  cycles: number;
  reference?: number | null;
}>();

const wrap = ref<HTMLDivElement>();
const W = ref(560);
const H = 180;
const M = { l: 44, r: 12, t: 12, b: 34 };
const hover = ref<number | null>(null);
let ro: ResizeObserver | undefined;
onMounted(() => {
  ro = new ResizeObserver(
    ([e]) => (W.value = Math.max(260, Math.floor(e!.contentRect.width))),
  );
  ro.observe(wrap.value!);
});
onBeforeUnmount(() => ro?.disconnect());

const values = computed(() => props.cts.filter((c): c is number => c != null));
const undetected = computed(() => props.cts.length - values.value.length);
const lo = computed(() =>
  values.value.length ? Math.floor(Math.min(...values.value) - 0.5) : 0,
);
const hi = computed(() =>
  values.value.length ? Math.ceil(Math.max(...values.value) + 0.5) : 1,
);
const bins = computed(() => {
  const span = hi.value - lo.value;
  const n = Math.min(40, Math.max(8, Math.round(span / 0.25)));
  const w = span / n;
  const out = Array.from({ length: n }, (_, i) => ({
    from: lo.value + i * w,
    to: lo.value + (i + 1) * w,
    count: 0,
  }));
  for (const v of values.value)
    out[Math.min(n - 1, Math.floor((v - lo.value) / w))]!.count++;
  return out;
});
const maxCount = computed(() => Math.max(1, ...bins.value.map((b) => b.count)));
const x = (v: number) =>
  M.l + ((v - lo.value) / (hi.value - lo.value || 1)) * (W.value - M.l - M.r);
const y = (c: number) => H - M.b - (c / maxCount.value) * (H - M.t - M.b);
const yTicks = computed(() => [
  0,
  Math.round(maxCount.value / 2),
  maxCount.value,
]);
const xTicks = computed(() => {
  const step = hi.value - lo.value > 10 ? 2 : 1;
  const out = [];
  for (let t = Math.ceil(lo.value); t <= hi.value; t += step) out.push(t);
  return out;
});
const ariaLabel = computed(
  () =>
    `Histogram of Ct over ${props.cts.length} simulated replicates; ${undetected.value} not detected.`,
);
</script>

<style scoped>
.axis {
  font-family: var(--font-mono);
  font-size: 11px;
  fill: var(--muted);
}
.gridline {
  stroke: var(--line);
}
.baseline {
  stroke: var(--line-strong);
  stroke-opacity: 0.35;
}
.bar {
  fill: var(--series-1);
  outline: none;
}
.bar.on,
.bar:focus-visible {
  fill: color-mix(in srgb, var(--series-1) 75%, var(--ink));
}
.ref {
  stroke: var(--ink);
  stroke-opacity: 0.5;
  stroke-dasharray: 3 3;
}
.tip {
  position: absolute;
  pointer-events: none;
  display: flex;
  flex-direction: column;
  gap: 2px;
  padding: 8px 10px;
  border-radius: 10px;
  border: 1px solid var(--glass-border);
}
</style>
