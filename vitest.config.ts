import { defineConfig } from "vitest/config";

// The PCR engine (utils/pcr) is plain TypeScript with no Nuxt or Vue imports,
// so it is tested in plain Node without the Nuxt test environment.
export default defineConfig({
  test: {
    include: ["tests/**/*.test.ts"],
    environment: "node",
  },
});
