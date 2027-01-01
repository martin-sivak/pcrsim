// PCRsim: static site (simulator plus documentation pages), prerendered at build time. No cookies,
// no analytics, no login; every computation runs in the visitor's browser.
import tailwindcss from "@tailwindcss/vite";

export default defineNuxtConfig({
  compatibilityDate: "2024-11-01",
  devtools: { enabled: false },
  css: ["~/assets/css/main.css"],
  // components by file name (<GelCanvas>, <AmpChart>), not folder-prefixed (<PcrGelCanvas>):
  // the pages use the short names, as on martin-sivak.com where the simulator started
  components: [{ path: "~/components", pathPrefix: false }],
  modules: ["@nuxtjs/color-mode", "@nuxt/fonts"],
  app: {
    head: {
      htmlAttrs: { lang: "en" },
      meta: [
        { name: "author", content: "Martin Sivák" },
        { name: "theme-color", content: "#f6f6f2", media: "(prefers-color-scheme: light)" },
        { name: "theme-color", content: "#0d0f10", media: "(prefers-color-scheme: dark)" },
        { property: "og:type", content: "website" },
        { property: "og:site_name", content: "PCRsim" },
        { property: "og:image", content: "https://pcrsim.martin-sivak.com/og.png" },
        { property: "og:image:width", content: "1200" },
        { property: "og:image:height", content: "630" },
        { property: "og:image:alt", content: "PCRsim: a PCR and qPCR simulator that runs in the browser and says where it is wrong" },
        { name: "twitter:card", content: "summary_large_image" },
        { name: "twitter:image", content: "https://pcrsim.martin-sivak.com/og.png" },
      ],
      link: [
        { rel: "icon", href: "/favicon.ico", sizes: "32x32" },
        { rel: "icon", type: "image/svg+xml", href: "/favicon.svg" },
        { rel: "apple-touch-icon", href: "/apple-touch-icon.png" },
      ],
    },
  },
  colorMode: {
    classSuffix: "",
    preference: "system",
    fallback: "light",
    // keep the preference in localStorage only; no cookie
    storage: "localStorage",
  },
  fonts: {
    families: [
      { name: "Geist", provider: "google", weights: [400, 500], subsets: ["latin", "latin-ext"], preload: true },
      { name: "Geist Mono", provider: "google", weights: [400], subsets: ["latin", "latin-ext"] },
    ],
  },
  nitro: { prerender: { routes: ["/", "/how-it-works", "/validation"], crawlLinks: true } },
  vite: { plugins: [tailwindcss()] },
});
