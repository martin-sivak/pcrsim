// =============================================================================
// Sequence handling: parsing (raw / FASTA / GenBank-style numbered text),
// validation, reverse complement and GC content.
// Pure functions, no UI dependencies.
// =============================================================================

export interface ParsedSequence {
  /** Uppercase sequence, DNA alphabet (U converted to T) */
  seq: string;
  /** FASTA header of the first record, if any */
  name?: string;
  errors: string[];
  warnings: string[];
}

/** IUPAC nucleotide codes (Cornish-Bowden 1985) */
const IUPAC = "ACGTRYSWKMBDHVN";
const COMPLEMENT: Record<string, string> = {
  A: "T",
  C: "G",
  G: "C",
  T: "A",
  R: "Y",
  Y: "R",
  S: "S",
  W: "W",
  K: "M",
  M: "K",
  B: "V",
  V: "B",
  D: "H",
  H: "D",
  N: "N",
};

/**
 * Parse pasted sequence text. Accepts raw sequence, FASTA (only the first
 * record is used) and GenBank ORIGIN-style text with position numbers.
 */
export function parseSequence(
  input: string,
  opts: { allowAmbiguous?: boolean } = {},
): ParsedSequence {
  const errors: string[] = [];
  const warnings: string[] = [];
  let name: string | undefined;

  const lines = input.split(/\r?\n/);
  const body: string[] = [];
  let records = 0;
  for (const line of lines) {
    if (line.startsWith(">")) {
      records++;
      if (records === 1) name = line.slice(1).trim() || undefined;
      continue;
    }
    if (records > 1) continue;
    body.push(line);
  }
  if (records > 1)
    warnings.push(`Found ${records} FASTA records; only the first is used.`);

  // Drop whitespace and GenBank position numbers
  let seq = body
    .join("")
    .replace(/[\s\d]/g, "")
    .toUpperCase();
  if (seq.includes("U")) {
    seq = seq.replace(/U/g, "T");
    warnings.push("RNA bases (U) were converted to T.");
  }

  const bad = new Set<string>();
  for (const ch of seq) if (!IUPAC.includes(ch)) bad.add(ch);
  if (bad.size)
    errors.push(`Invalid characters: ${[...bad].slice(0, 8).join(" ")}`);

  const ambiguous = seq.replace(/[ACGT]/g, "").length;
  if (ambiguous && !bad.size) {
    if (opts.allowAmbiguous) {
      warnings.push(
        `${ambiguous} ambiguous base(s) (e.g. N). They never pair in the binding search.`,
      );
    } else {
      errors.push("Ambiguous (degenerate) bases are not supported in primers.");
    }
  }
  return { seq, name, errors, warnings };
}

export function complement(seq: string): string {
  let out = "";
  for (const ch of seq) out += COMPLEMENT[ch] ?? "N";
  return out;
}

export function reverseComplement(seq: string): string {
  let out = "";
  for (let i = seq.length - 1; i >= 0; i--) out += COMPLEMENT[seq[i]!] ?? "N";
  return out;
}

/** Fraction of G/C among unambiguous bases (0–1) */
export function gcFraction(seq: string): number {
  let gc = 0;
  let n = 0;
  for (const ch of seq) {
    if (ch === "G" || ch === "C") {
      gc++;
      n++;
    } else if (ch === "A" || ch === "T") n++;
  }
  return n ? gc / n : 0;
}

/** Self-complementary (palindromic) duplexes need the symmetry correction */
export function isSelfComplementary(seq: string): boolean {
  return seq === reverseComplement(seq);
}

/** Average mass of one base pair of double-stranded DNA, g/mol (sodium salt) */
export const BP_MASS = 650;
export const AVOGADRO = 6.02214076e23;

/** Copies of a dsDNA molecule of `lengthBp` in `ng` nanograms */
export function copiesFromMass(ng: number, lengthBp: number): number {
  return (ng * 1e-9 * AVOGADRO) / (lengthBp * BP_MASS);
}

/** Mass in ng of `copies` dsDNA molecules of `lengthBp` */
export function massFromCopies(copies: number, lengthBp: number): number {
  return (copies * lengthBp * BP_MASS * 1e9) / AVOGADRO;
}
