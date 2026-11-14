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

export interface TemplateRecord {
  name: string;
  seq: string;
  /** Share of the template amount (0–1, normalised over all records) */
  fraction: number;
}

/**
 * Parse one or more FASTA records as a template mixture. A header may carry
 * its share as `fraction=0.3` (or `abundance=`/`frac=`); records without one
 * split the remainder equally. Plain sequence without a header is a single
 * record.
 */
export function parseTemplates(input: string): {
  records: TemplateRecord[];
  errors: string[];
  warnings: string[];
} {
  const errors: string[] = [];
  const warnings: string[] = [];
  const chunks: { header?: string; body: string[] }[] = [];
  for (const line of input.split(/\r?\n/)) {
    if (line.startsWith(">"))
      chunks.push({ header: line.slice(1).trim(), body: [] });
    else {
      if (!chunks.length) chunks.push({ body: [] });
      chunks.at(-1)!.body.push(line);
    }
  }
  const parsed = chunks
    .map((c, i) => {
      const p = parseSequence(c.body.join("\n"), { allowAmbiguous: true });
      const label = c.header?.split(/\s+/)[0] || `template ${i + 1}`;
      p.errors.forEach((e) => errors.push(`${label}: ${e}`));
      p.warnings.forEach((w) => warnings.push(`${label}: ${w}`));
      const m = c.header?.match(/\b(?:fraction|abundance|frac)=([\d.eE+-]+)/);
      const share = m ? Number(m[1]) : NaN;
      return {
        name:
          c.header
            ?.replace(/\s*\b(?:fraction|abundance|frac)=\S+/, "")
            .trim() || label,
        seq: p.seq,
        share: Number.isFinite(share) && share >= 0 ? share : NaN,
      };
    })
    .filter((r) => r.seq.length > 0);
  const given = parsed.filter((r) => !Number.isNaN(r.share));
  const sumGiven = given.reduce((s, r) => s + r.share, 0);
  const rest = parsed.length - given.length;
  if (sumGiven > 1 + 1e-9 && rest > 0)
    warnings.push(
      "Template fractions add up to more than 1; records without a fraction get none.",
    );
  const each = rest ? Math.max(0, 1 - sumGiven) / rest : 0;
  const raw = parsed.map((r) => (Number.isNaN(r.share) ? each : r.share));
  const total = raw.reduce((s, x) => s + x, 0) || 1;
  return {
    records: parsed.map((r, i) => ({
      name: r.name,
      seq: r.seq,
      fraction: raw[i]! / total,
    })),
    errors,
    warnings,
  };
}

/** Average mass of one nucleotide of single-stranded RNA, g/mol */
export const RNA_NT_MASS = 320;

/** Copies of an RNA molecule of `lengthNt` in `ng` nanograms */
export function copiesFromRnaMass(ng: number, lengthNt: number): number {
  return (ng * 1e-9 * AVOGADRO) / (lengthNt * RNA_NT_MASS);
}
