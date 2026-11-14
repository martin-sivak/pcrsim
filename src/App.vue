<template>
  <section
    aria-labelledby="pcr-h"
    class="site-wrap flex flex-col gap-10 pt-[clamp(56px,8vw,112px)] pb-24"
  >
    <div class="section-head">
      <span class="label">Tools — PCR</span>
      <div class="head-main flex flex-col gap-4">
        <h1
          id="pcr-h"
          class="m-0 text-[clamp(36px,4.6vw,64px)] leading-[1.04] font-medium tracking-[-0.035em] text-balance"
        >
          PCR simulator
        </h1>
        <p class="text-body m-0 max-w-[640px]">Work in progress.</p>
      </div>
    </div>
  </section>
</template>

<script setup lang="ts">
import { site } from "~/data/site";

useSeoMeta({
  title: `PCR simulator · ${site.meta.name}`,
  robots: "noindex, nofollow",
});

useHead({ titleTemplate: null });
</script>
