// =============================================================================
// Polymerase errors and PCR-mediated recombination (chimeras).
//
// Error rates are per base per template doubling as defined by Potapov & Ong
// (2017) PLoS ONE 12:e0169774: after n doublings the fraction of bases in
// error is f = n·e/2, with n = log2(final / input). Hence, for an amplicon
// of length L, the mean number of errors per molecule is L·n·e/2 and the
// error-free fraction is ≈ exp(−L·n·e/2) (Poisson).
// The same paper measured Taq-mediated recombination at 1.1·10⁻⁴ per base
// per doubling; we apply it with the same convention to the distance D
// between the outermost sites where two related templates differ:
//   chimera fraction ≈ (n·r·D/2) · 4x(1 − x)
// where x is one template's share of the pair (4x(1 − x) = 1 for a 1:1
// mix, as in the measurement; partners must come from the other template).
// Capped at 0.5 (fully scrambled). Recombination rises with incomplete
// extension (Judo et al. 1998 Nucleic Acids Res 26:1819); that dependence
// is not modelled, so values are for standard cycling.
// Fidelity also depends on Mg2+ and dNTP balance (Eckert & Kunkel 1990);
// the rates here are for each vendor's recommended buffer.
// =============================================================================

export function doublings(finalCopies: number, inputCopies: number): number {
  if (!(finalCopies > 0) || !(inputCopies > 0)) return 0;
  return Math.max(0, Math.log2(finalCopies / inputCopies));
}

export function errorSummary(lengthBp: number, n: number, rate: number) {
  const mutationsPerMolecule = (lengthBp * n * rate) / 2;
  return {
    doublings: n,
    mutationsPerMolecule,
    errorFree: Math.exp(-mutationsPerMolecule),
  };
}

/** Positions where two equal-length sequences differ */
export function differences(a: string, b: string): number[] {
  const out: number[] = [];
  for (let i = 0; i < Math.min(a.length, b.length); i++)
    if (a[i] !== b[i]) out.push(i);
  return out;
}

export function chimeraFraction(
  spanBp: number,
  n: number,
  rate: number,
  shareA: number,
): number {
  const mix = 4 * shareA * (1 - shareA);
  return Math.min(0.5, ((n * rate * spanBp) / 2) * mix);
}
