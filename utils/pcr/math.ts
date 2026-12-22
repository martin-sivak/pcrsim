// Small numeric helpers shared by the PCR engine.

/** Standard normal CDF (Abramowitz & Stegun 7.1.26, |error| < 1.5e-7) */
export function phi(x: number): number {
  const t = 1 / (1 + (0.3275911 * Math.abs(x)) / Math.SQRT2);
  const y =
    1 -
    ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) *
      t +
      0.254829592) *
      t *
      Math.exp(-(x * x) / 2);
  return x >= 0 ? (1 + y) / 2 : (1 - y) / 2;
}

/** Seeded PRNG (mulberry32), uniform in [0, 1) */
export function mulberry32(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Standard normal deviate (Box–Muller) */
export function gaussian(rnd: () => number): number {
  const u = Math.max(rnd(), 1e-12);
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rnd());
}

/** Poisson deviate: Knuth for small means, normal approximation above 50 */
export function poisson(mean: number, rnd: () => number): number {
  if (mean <= 0) return 0;
  if (mean > 50)
    return Math.max(0, Math.round(mean + Math.sqrt(mean) * gaussian(rnd)));
  const L = Math.exp(-mean);
  let k = 0;
  let p = 1;
  do {
    k++;
    p *= rnd();
  } while (p > L);
  return k - 1;
}

/** Binomial deviate: exact for n ≤ 60, normal approximation above */
export function binomial(n: number, p: number, rnd: () => number): number {
  if (n <= 0 || p <= 0) return 0;
  if (p >= 1) return n;
  if (n <= 60) {
    let k = 0;
    for (let i = 0; i < n; i++) if (rnd() < p) k++;
    return k;
  }
  const mu = n * p;
  const sd = Math.sqrt(n * p * (1 - p));
  return Math.min(n, Math.max(0, Math.round(mu + sd * gaussian(rnd))));
}

/**
 * Free Mg2+ (M) with two competing 1:1 ligands, by bisection on the mass
 * balance Mg_t = m·(1 + K1·L1/(1 + K1·m) + K2·L2/(1 + K2·m)).
 */
export function freeMgTwoLigands(
  mgT: number,
  l1: number,
  k1: number,
  l2: number,
  k2: number,
): number {
  if (mgT <= 0) return 0;
  let lo = 0;
  let hi = mgT;
  for (let it = 0; it < 60; it++) {
    const m = (lo + hi) / 2;
    const bound = (m * k1 * l1) / (1 + k1 * m) + (m * k2 * l2) / (1 + k2 * m);
    if (m + bound > mgT) hi = m;
    else lo = m;
  }
  return (lo + hi) / 2;
}
