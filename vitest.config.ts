import { defineConfig } from "vitest/config";

// On a build machine (Vercel sets VERCEL, most CI sets CI) the heavy benchmark
// files run one at a time: in parallel they starve the runner on a small
// machine and vitest aborts with an RPC timeout ("onTaskUpdate").
const ci = !!(process.env.VERCEL || process.env.CI);

// The PCR engine (utils/pcr) is plain TypeScript with no Nuxt or Vue imports,
// so it is tested in plain Node without the Nuxt test environment.
export default defineConfig({
  test: {
    include: ["tests/**/*.test.ts"],
    environment: "node",
    // child processes rather than worker threads: a test that blocks for
    // seconds cannot stall the runner's messaging
    pool: "forks",
    fileParallelism: !ci,
    // the suite gates every build (prebuild); simulation tests can exceed
    // the 5 s default on a loaded machine, which must not fail a deploy
    testTimeout: ci ? 180000 : 30000,
    hookTimeout: ci ? 180000 : 30000,
  },
});
