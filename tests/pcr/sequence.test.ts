import { describe, expect, it } from "vitest";
import {
  complement,
  copiesFromMass,
  gcFraction,
  isSelfComplementary,
  massFromCopies,
  parseSequence,
  reverseComplement,
} from "../../utils/pcr/sequence";

describe("parseSequence", () => {
  it("strips FASTA header, whitespace and numbers", () => {
    const p = parseSequence(">seq1 test\nacgt acgt\n  11 ggcc\n");
    expect(p.seq).toBe("ACGTACGTGGCC");
    expect(p.name).toBe("seq1 test");
    expect(p.errors).toEqual([]);
  });

  it("uses only the first FASTA record", () => {
    const p = parseSequence(">a\nAAAA\n>b\nCCCC");
    expect(p.seq).toBe("AAAA");
    expect(p.warnings[0]).toMatch(/2 FASTA records/);
  });

  it("converts U to T", () => {
    expect(parseSequence("ACGU").seq).toBe("ACGT");
  });

  it("rejects invalid characters", () => {
    expect(parseSequence("ACGTXZ").errors[0]).toMatch(/X Z/);
  });

  it("rejects ambiguous bases unless allowed", () => {
    expect(parseSequence("ACGNT").errors.length).toBe(1);
    const p = parseSequence("ACGNT", { allowAmbiguous: true });
    expect(p.errors).toEqual([]);
    expect(p.warnings.length).toBe(1);
  });
});

describe("complements", () => {
  it("reverse complements", () => {
    expect(reverseComplement("ATGCGTAC")).toBe("GTACGCAT");
    expect(reverseComplement("")).toBe("");
  });
  it("is an involution", () => {
    const s = "AGCTTAGGCATNRYKM";
    expect(reverseComplement(reverseComplement(s))).toBe(s);
  });
  it("complements IUPAC codes", () => {
    expect(complement("RYKMBVDHSWN")).toBe("YRMKVBHDSWN");
  });
  it("detects self-complementary sequences", () => {
    expect(isSelfComplementary("GAATTC")).toBe(true);
    expect(isSelfComplementary("GAATTA")).toBe(false);
  });
});

describe("gcFraction", () => {
  it("counts G and C", () => {
    expect(gcFraction("GGCCAATT")).toBe(0.5);
    expect(gcFraction("GGGG")).toBe(1);
    expect(gcFraction("")).toBe(0);
  });
  it("ignores ambiguous bases", () => {
    expect(gcFraction("GCNN")).toBe(1);
  });
});

describe("mass/copy conversion", () => {
  it("1 ng of a 3.1 Gb genome is ~300 copies", () => {
    expect(copiesFromMass(1, 3.1e9)).toBeCloseTo(299, 0);
  });
  it("round-trips", () => {
    expect(massFromCopies(copiesFromMass(5, 1000), 1000)).toBeCloseTo(5, 10);
  });
});
