<template>
  <div ref="wrap" class="w-full">
    <canvas
      ref="canvas"
      role="img"
      :aria-label="ariaLabel"
      class="block w-full rounded-[14px]"
      :style="{ height: `${height}px` }"
    />
  </div>
</template>

<script setup lang="ts">
import { GEL_THEMES, renderGel, type GelLane } from "~/utils/gel/render";

const props = withDefaults(
  defineProps<{
    lanes: GelLane[];
    migration: (size: number) => number;
    intensity: (amount: number) => number;
    formatSize?: (size: number) => string;
    theme?: "uv" | "inverted";
    height?: number;
    ariaLabel?: string;
  }>(),
  { theme: "uv", height: 380, ariaLabel: "Simulated gel image" },
);

const wrap = ref<HTMLDivElement>();
const canvas = ref<HTMLCanvasElement>();
const width = ref(0);

function draw() {
  const c = canvas.value;
  if (!c || !width.value) return;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  c.width = Math.round(width.value * dpr);
  c.height = Math.round(props.height * dpr);
  const ctx = c.getContext("2d");
  if (!ctx) return;
  renderGel(ctx, props.lanes, {
    width: width.value,
    height: props.height,
    dpr,
    migration: props.migration,
    intensity: props.intensity,
    formatSize: props.formatSize,
    theme: GEL_THEMES[props.theme],
    font: "11px 'Geist Mono', ui-monospace, monospace",
  });
}

let ro: ResizeObserver | undefined;
let frame = 0;
const schedule = () => {
  cancelAnimationFrame(frame);
  frame = requestAnimationFrame(draw);
};

onMounted(() => {
  ro = new ResizeObserver(([e]) => {
    width.value = Math.floor(e!.contentRect.width);
    schedule();
  });
  ro.observe(wrap.value!);
});
onBeforeUnmount(() => {
  ro?.disconnect();
  cancelAnimationFrame(frame);
});
watch(
  () => [
    props.lanes,
    props.migration,
    props.intensity,
    props.theme,
    props.height,
  ],
  schedule,
);
</script>
