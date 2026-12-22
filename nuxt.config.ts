// PCRsim: static single-page site, prerendered at build time. No cookies,
// no analytics, no login; every computation runs in the visitor's browser.
import tailwindcss from "@tailwindcss/vite";

export default defineNuxtConfig({
  compatibilityDate: "2024-11-01",
  devtools: { enabled: false },
  css: ["~/assets/css/main.css"],
  modules: ["@nuxtjs/color-mode", "@nuxt/fonts"],
  app: {
    head: {
      htmlAttrs: { lang: "en" },
      link: [
        { rel: "icon", href: "/favicon.ico", sizes: "32x32" },
        { rel: "icon", type: "image/svg+xml", href: "/favicon.svg" },
        { rel: "apple-touch-icon", href: "/apple-touch-icon.png" },
        { rel: "canonical", href: "https://pcrsim.martin-sivak.com/" },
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
  nitro: { prerender: { routes: ["/"], crawlLinks: true } },
  vite: { plugins: [tailwindcss()] },
});
