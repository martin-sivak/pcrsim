import { describe, expect, it } from "vitest";
import ref from "../fixtures/structure-reference.json";
import { analyzePair, analyzePrimer } from "../../utils/pcr/analysis";
import { DEFAULT_SALT, type SaltConditions } from "../../utils/pcr/thermo/nn";
import {
  dimer,
  hairpin,
  hairpinLoopDG,
} from "../../utils/pcr/thermo/structure";

// Same conditions as the Primer3 reference (thal defaults)
const P3: SaltConditions = {
  monovalentMm: 50,
  mgMm: 1.5,
  dntpMm: 0.6,
  oligoNm: 50,
  method: "santalucia1998",
};

describe("hairpin loop penalty", () => {
  it("uses tabulated values for small loops and grows slowly beyond 9 nt", () => {
    expect(hairpinLoopDG(3)).toBeCloseTo(3.5, 6);
    expect(hairpinLoopDG(9)).toBeCloseTo(4.5, 6);
    expect(hairpinLoopDG(20)).toBeGreaterThan(4.5);
    expect(hairpinLoopDG(20)).toBeLessThan(6);
  });
});

describe("structure search", () => {
  it("finds the stem of a designed hairpin and marks 3'-end pairing", () => {
    const h = hairpin("ACGTCGACGTTTTTACGTCGACGT", P3)!;
    expect(h.pairs).toBeGreaterThanOrEqual(8);
    expect(h.threePrime).toBe(true);
  });

  it("finds the full self-dimer of a palindrome", () => {
    const d = dimer("GAATTCGCGGCCGCGAATTC", "GAATTCGCGGCCGCGAATTC", P3);
    expect(d.any!.pairs).toBe(20);
    expect(d.threePrime).not.toBeNull();
  });

  it("returns null when nothing pairs", () => {
    expect(hairpin("TTTTTTTTTTTTTTTTTTTT", P3)).toBeNull();
    expect(dimer("TTTTTTTTTT", "TTTTTTTTTT", P3).any).toBeNull();
  });

  it("draws a duplex with bars under paired bases", () => {
    const d = dimer("AAAAGGGCCC", "TTTTGGGCCC", P3).any!;
    expect(d.diagram).toHaveLength(3);
    expect(d.diagram[1]!.split("|").length - 1).toBe(d.pairs);
  });
});

// Phase-1 benchmark against Primer3 thal. Ungapped stems omit dangling ends,
// terminal mismatches and internal loops, so weak structures come out less
// stable than thal's. These bounds document the current accuracy.
describe("benchmark vs Primer3 thal (ungapped approximation)", () => {
  const all = [
    ...ref.hairpin.map((r) => ({ ref: r.dG, me: hairpin(r.seq, P3)?.dG })),
    ...ref.homodimer.map((r) => ({
      ref: r.dG,
      me: dimer(r.seq, r.seq, P3).any?.dG,
    })),
    ...ref.heterodimer.map((r) => ({
      ref: r.dG,
      me: dimer(r.a, r.b, P3).any?.dG,
    })),
  ].filter(
    (x): x is { ref: number; me: number } => x.ref != null && x.me != null,
  );

  it("never predicts a structure much more stable than thal", () => {
    for (const x of all) expect(x.me).toBeGreaterThan(x.ref - 1);
  });

  it("is within 1.5 kcal/mol for strong ungapped structures (|ΔG| > 10, excluding gapped)", () => {
    const strong = all.filter((x) => x.ref < -10 && x.me < -12);
    expect(strong.length).toBeGreaterThanOrEqual(4);
    for (const x of strong) expect(Math.abs(x.me - x.ref)).toBeLessThan(1.5);
  });
});

describe("primer report", () => {
  it("flags a 3'-complementary primer pair", () => {
    const f = analyzePrimer("ACGTACGTAAACCCGGGTTT", DEFAULT_SALT, "Forward");
    const r = analyzePrimer("TTTAAACCCGGGTTTACGTA", DEFAULT_SALT, "Reverse");
    const pair = analyzePair(f, r, DEFAULT_SALT);
    expect(pair.warnings.some((w) => /3' end/.test(w.text))).toBe(true);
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

  it("gives few warnings for a validated primer", () => {
    const f = analyzePrimer("CATGTACGTTGCTATCCAGGC", DEFAULT_SALT);
    expect(f.warnings.filter((w) => w.level !== "info")).toEqual([]);
  });
});
