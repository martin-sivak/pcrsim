<template>
  <div class="flex min-h-screen flex-col overflow-x-clip">
    <header class="border-line border-b">
      <div class="site-wrap flex items-center justify-between gap-4 py-4 text-[14px]">
        <a href="/" class="mono font-medium">PCRsim</a>
        <nav class="text-muted flex flex-wrap gap-x-5 gap-y-1">
          <a href="/how-it-works" class="ul">How it works</a>
          <a href="/validation" class="ul">Validation</a>
          <a href="https://github.com/martin-sivak/pcrsim" class="ul">Source</a>
        </nav>
      </div>
    </header>
    <main id="main" class="flex-1">
      <NuxtPage />
    </main>
    <footer class="border-line border-t">
      <div class="site-wrap text-muted flex flex-wrap items-center justify-between gap-x-8 gap-y-3 py-8 text-[13px]">
        <span class="mono">PCRsim · free to use · MIT licence · no login, no cookies, nothing leaves your browser</span>
        <span>
          by <a href="https://martin-sivak.com" class="ul">Martin Sivák</a>
        </span>
      </div>
    </footer>
  </div>
</template>
