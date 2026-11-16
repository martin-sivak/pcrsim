import { defineConfig } from "vitest/config";

// The PCR engine (utils/pcr) is plain TypeScript with no Nuxt or Vue imports,
// so it is tested in plain Node without the Nuxt test environment.
export default defineConfig({
  test: {
    include: ["tests/**/*.test.ts"],
    environment: "node",
    // the suite gates every build (prebuild); simulation tests can exceed
    // the 5 s default on a loaded machine, which must not fail a deploy
    testTimeout: 30000,
  },
});
