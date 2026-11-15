import { describe, expect, it } from "vitest";
import { analyzePair, analyzePrimer } from "../../utils/pcr/analysis";
import {
  foldDimer,
  foldHairpin,
  siteDuplex,
} from "../../utils/pcr/thermo/fold";
import { DEFAULT_SALT, nnParams } from "../../utils/pcr/thermo/nn";
import { dimer, hairpin } from "../../utils/pcr/thermo/structure";
import { P3 } from "./benchStats";

describe("MFE folding", () => {
  it("folds a designed hairpin with its 3' end paired", () => {
    const h = foldHairpin("ACGTCGACGTTTTTACGTCGACGT", P3)!;
    expect(h.pairs.length).toBe(10);
    expect(h.threePrime).toBe(true);
    expect(h.dG).toBeLessThan(-8);
  });

  it("finds the full self-dimer of a palindrome", () => {
    const d = foldDimer("GAATTCGCGGCCGCGAATTC", "GAATTCGCGGCCGCGAATTC", P3)!;
    expect(d.pairs.length).toBe(20);
    expect(d.threePrime).toBe(true);
  });

  it("returns null when nothing pairs", () => {
    expect(foldHairpin("TTTTTTTTTTTTTTTTTTTT", P3)).toBeNull();
    expect(foldDimer("TTTTTTTTTT", "TTTTTTTTTT", P3)).toBeNull();
  });

  it("is symmetric in the order of the two strands", () => {
    const a = "ACGTACGTAAACCCGGGTTT";
    const b = "TTTAAACCCGGGTTTACGTA";
    expect(foldDimer(a, b, P3)!.dG).toBeCloseTo(foldDimer(b, a, P3)!.dG, 6);
  });

  it("bridges an internal loop that an ungapped search would miss", () => {
    // two 8-bp complementary blocks separated by a 3×3 internal loop
    const a = "GCGTCCAGAAAGCAGGACGC";
    const b = "GCGTCCTGCTTTCTGGACGC".replace("TTT", "CCC");
    const d = foldDimer(a, b, P3)!;
    expect(d.pairs.length).toBeGreaterThan(14);
  });

  it("anchored search only returns 3'-paired structures", () => {
    const d = foldDimer(
      "CATGTACGTTGCTATCCAGGC",
      "CTCCTTAATGTCACGCACGAT",
      P3,
      37,
      true,
    );
    if (d) expect(d.threePrime).toBe(true);
  });

  it("draws aligned structures", () => {
    const d = foldDimer("ACGTACGTAAACCCGGGTTT", "TTTAAACCCGGGTTTACGTA", P3)!;
    expect(d.diagram).toHaveLength(3);
    expect(d.diagram[1]!.split("|").length - 1).toBe(d.pairs.length);
  });
});

describe("primer/site duplexes", () => {
  const primer = "CATGTACGTTGCTATCCAGGC";
  it("reduce to the Watson–Crick nearest-neighbour sum for a perfect site", () => {
    const s = siteDuplex(primer, primer)!;
    const p = nnParams(primer);
    expect(s.dH).toBeCloseTo(p.dH, 6);
    // 2004 initiation (−5.7) vs 1998 per-end initiation (−5.6 for GC/GC ends)
    expect(Math.abs(s.dS - p.dS)).toBeLessThan(0.2);
  });
  it("are destabilised more by a central mismatch than a terminal one", () => {
    const mid = primer.slice(0, 10) + "A" + primer.slice(11);
    const end = primer.slice(0, -1) + "A";
    const g = (s: string) => {
      const d = siteDuplex(primer, s)!;
      return d.dH - (310.15 * d.dS) / 1000;
    };
    expect(g(mid)).toBeGreaterThan(g(end));
    expect(g(end)).toBeGreaterThan(g(primer));
  });
});

describe("primer report", () => {
  it("flags a 3'-complementary primer pair", () => {
    const f = analyzePrimer("ACGTACGTAAACCCGGGTTT", DEFAULT_SALT, "Forward");
    const r = analyzePrimer("TTTAAACCCGGGTTTACGTA", DEFAULT_SALT, "Reverse");
    expect(
      analyzePair(f, r, DEFAULT_SALT).warnings.some((w) =>
        /3' end/.test(w.text),
      ),
    ).toBe(true);
  });

  it("flags runs, GC-rich 3' ends and Tm mismatch", () => {
    const f = analyzePrimer("ATTTTTTAGCAGTCAGGCGGC", DEFAULT_SALT, "Forward");
    expect(f.longestRun).toBe(6);
    expect(f.gcClamp).toBe(5);
    const texts = f.warnings.map((w) => w.text).join(" ");
    expect(texts).toMatch(/run of 6/);
    expect(texts).toMatch(/5 G\/C/);
    const r = analyzePrimer("ATATATTAAATTATAATATAA", DEFAULT_SALT, "Reverse");
    expect(analyzePair(f, r, DEFAULT_SALT).tmDifference).toBeGreaterThan(5);
  });

  it("flags a primer that folds back on its 3' end", () => {
    const p = analyzePrimer("ACGTCGACGTTTTTACGTCGACGT", DEFAULT_SALT, "Primer");
    expect(p.warnings.some((w) => /fold back on its 3' end/.test(w.text))).toBe(
      true,
    );
  });

  it("gives no warnings beyond notes for validated primers", () => {
    for (const s of [
      "CATGTACGTTGCTATCCAGGC",
      "CTCCTTAATGTCACGCACGAT",
      "GGAGCGAGATCCCTCCAAAAT",
      "GGCTGTTGTCATACTTCTCATGG",
    ]) {
      const f = analyzePrimer(s, DEFAULT_SALT);
      expect(
        f.warnings.filter((w) => w.level !== "info"),
        s,
      ).toEqual([]);
    }
  });

  it("exposes duplex parameters for kinetics", () => {
    const d = dimer(
      "ACGTACGTAAACCCGGGTTT",
      "TTTAAACCCGGGTTTACGTA",
      DEFAULT_SALT,
    ).threePrime!;
    expect(d.params.length).toBe(d.pairs);
    expect(d.params.dH).toBeLessThan(0);
    expect(hairpin("TTTTTTTTTTTTTTTTTTTT", DEFAULT_SALT)).toBeNull();
  });
});

describe("self-dimer Tm", () => {
  it("uses C_T for two copies of one strand, C_T/4 for two strands", async () => {
    const { foldDimer } = await import("../../utils/pcr/thermo/fold");
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    const a = "ACGTGCATGCACGTTTTT";
    const self = foldDimer(a, a, DEFAULT_SALT)!;
    const other = foldDimer(a, a + "A", DEFAULT_SALT)!;
    // same helix; identical strands melt higher by R·ln 4 in the denominator
    const expected =
      (self.dH * 1000) /
        (self.dS + 1.987 * Math.log(DEFAULT_SALT.oligoNm * 1e-9)) -
      273.15;
    expect(self.tm).toBeCloseTo(expected, 6);
    expect(Number.isFinite(other.tm)).toBe(true);
  });
});

describe("long hairpin loops", () => {
  it("keep getting less stable beyond the 30-nt table (log extrapolation)", async () => {
    const { foldHairpin } = await import("../../utils/pcr/thermo/fold");
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    const stem = "GCGCGCGCGC";
    const rc = "GCGCGCGCGC";
    const dG = (n: number) =>
      foldHairpin(stem + "T".repeat(n) + rc, DEFAULT_SALT)!.dG;
    expect(dG(40)).toBeGreaterThan(dG(30));
    expect(dG(60) - dG(30)).toBeCloseTo(
      (2.44 * 1.987 * 310.15 * Math.log(2)) / 1000,
      2,
    );
  });
});

describe("palindromic self-dimers", () => {
  it("pair fully, take the symmetry term, and the most stable is never weaker than the 3'-anchored", async () => {
    const { dimer } = await import("../../utils/pcr/thermo/structure");
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    for (const s of ["TTTTGGATCCAAAA", "ATATGGCGCCATAT"]) {
      const d = dimer(s, s, DEFAULT_SALT);
      expect(d.any!.pairs).toBe(s.length);
      expect(d.any!.dG).toBeLessThanOrEqual(d.threePrime!.dG + 1e-9);
    }
  });
});

describe("extendable dimer symmetry", () => {
  it("does not add the self-complementary term to two different primers", async () => {
    const { extendableDimer } = await import(
      "../../utils/pcr/thermo/structure"
    );
    const { DEFAULT_SALT } = await import("../../utils/pcr/thermo/nn");
    const d = extendableDimer(
      "CCCCCCCCCCGGATCC",
      "AAAAAAAAGGATCCAAAAAA",
      DEFAULT_SALT,
    )!;
    expect(d.params.selfComplementary).toBe(false);
    const same = extendableDimer("AAAAGGATCC", "AAAAGGATCC", DEFAULT_SALT)!;
    expect(same.params.selfComplementary).toBe(true);
  });
});
