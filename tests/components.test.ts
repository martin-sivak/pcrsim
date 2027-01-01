// Every component a page uses by name must be registered under that name. With
// Nuxt's default folder prefix, components/pcr/GelCanvas.vue is <PcrGelCanvas>,
// and <GelCanvas> silently renders nothing (the gel and charts were blank).
import { readFileSync, readdirSync } from "node:fs";
import { basename, join } from "node:path";
import { describe, expect, it } from "vitest";

const root = join(__dirname, "..");
const files = (dir: string): string[] =>
  readdirSync(join(root, dir), { withFileTypes: true }).flatMap((e) =>
    e.isDirectory()
      ? files(join(dir, e.name))
      : e.name.endsWith(".vue")
        ? [join(dir, e.name)]
        : [],
  );

describe("components", () => {
  it("are registered by file name, without the folder prefix", () => {
    const cfg = readFileSync(join(root, "nuxt.config.ts"), "utf8");
    expect(cfg).toMatch(
      /components:\s*\[\{\s*path:\s*"~\/components",\s*pathPrefix:\s*false\s*\}\]/,
    );
  });

  it("every component tag used in pages and components matches a component file", () => {
    const names = new Set(files("components").map((f) => basename(f, ".vue")));
    const builtIn = new Set([
      "ClientOnly",
      "NuxtLink",
      "NuxtPage",
      "NuxtLayout",
      "Teleport",
      "Transition",
      "TransitionGroup",
      "KeepAlive",
      "Suspense",
      "Component",
    ]);
    const used = [...files("pages"), ...files("components"), "app.vue"].flatMap(
      (f) => {
        const tpl = readFileSync(join(root, f), "utf8").split("<script")[0]!;
        return [...tpl.matchAll(/<([A-Z][A-Za-z0-9]+)[\s/>]/g)].map(
          (m) => m[1]!,
        );
      },
    );
    const unknown = [...new Set(used)].filter(
      (n) => !names.has(n) && !builtIn.has(n),
    );
    expect(unknown).toEqual([]);
    expect(used).toContain("GelCanvas");
  });
});
