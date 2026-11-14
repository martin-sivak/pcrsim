import { describe, expect, it } from "vitest";
import {
  findBindingSites,
  mismatchExtensionFactor,
  predictProducts,
} from "../../utils/pcr/binding";
import { EXAMPLES } from "../../utils/pcr/examples";
import { parseSequence, reverseComplement } from "../../utils/pcr/sequence";
import { DEFAULT_SALT } from "../../utils/pcr/thermo/nn";

// Deterministic pseudo-random sequence (LCG) for synthetic templates
function randomSeq(n: number, seed = 7): string {
  let x = seed;
  let s = "";
  for (let i = 0; i < n; i++) {
    x = (x * 1103515245 + 12345) % 2 ** 31;
    s += "ACGT"[(x >> 16) & 3];
  }
  return s;
}

const F = "AGCGGATAACAATTTCACACAGGA";
const Rv = "GTAAAACGACGGCCAGTGAATTCG";

describe("findBindingSites", () => {
  it("finds an exact forward and reverse site", () => {
    const t =
      randomSeq(300) +
      F +
      randomSeq(200, 3) +
      reverseComplement(Rv) +
      randomSeq(300, 5);
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT).filter(
      (s) => s.mismatches === 0,
    );
    expect(sites).toHaveLength(2);
    const f = sites.find((s) => s.primer === 0)!;
    const r = sites.find((s) => s.primer === 1)!;
    expect(f).toMatchObject({ strand: "+", start: 300, end: 324 });
    expect(r).toMatchObject({ strand: "-", start: 524, end: 548 });
  });

  it("reports mismatch distance from the 3' end on both strands", () => {
    // mutate the 3'-terminal base of the forward site and base 2 from 3' of the reverse site
    const fSite = F.slice(0, -1) + (F.endsWith("A") ? "C" : "A");
    const rSite =
      Rv.slice(0, -3) + (Rv.at(-3) === "A" ? "C" : "A") + Rv.slice(-2);
    const t =
      randomSeq(200) +
      fSite +
      randomSeq(150, 9) +
      reverseComplement(rSite) +
      randomSeq(200, 4);
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT);
    const f = sites.find(
      (s) => s.primer === 0 && s.strand === "+" && s.start === 200,
    )!;
    const r = sites.find((s) => s.primer === 1 && s.strand === "-")!;
    expect(f.mismatchFrom3).toEqual([0]);
    expect(f.extensionFactor).toBe(mismatchExtensionFactor(0));
    expect(r.mismatchFrom3).toEqual([2]);
  });

  it("ignores sites with more than the allowed mismatches", () => {
    const bad = [...F]
      .map((c, i) => (i % 5 === 0 ? (c === "A" ? "C" : "A") : c))
      .join("");
    const t = randomSeq(200) + bad + randomSeq(200, 2);
    const sites = findBindingSites(t, [F], DEFAULT_SALT, { maxMismatches: 3 });
    expect(sites.some((s) => s.start === 200)).toBe(false);
  });

  it("weights 3'-proximal mismatches more heavily", () => {
    expect(mismatchExtensionFactor(0)).toBeLessThan(mismatchExtensionFactor(1));
    expect(mismatchExtensionFactor(1)).toBeLessThan(mismatchExtensionFactor(5));
    expect(mismatchExtensionFactor(10)).toBe(1);
  });

  it("never matches N in the template", () => {
    const t =
      randomSeq(100) + F.slice(0, 10) + "NN" + F.slice(12) + randomSeq(100, 8);
    const s = findBindingSites(t, [F], DEFAULT_SALT).find(
      (x) => x.start === 100,
    )!;
    expect(s.mismatches).toBe(2);
  });
});

describe("predictProducts", () => {
  it("predicts the intended product with primer sequences at both ends", () => {
    const insert = randomSeq(150, 11);
    const t =
      randomSeq(300) + F + insert + reverseComplement(Rv) + randomSeq(300, 5);
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT);
    const [p] = predictProducts(t, [F, Rv], sites);
    expect(p!.kind).toBe("target");
    expect(p!.length).toBe(F.length + 150 + Rv.length);
    expect(p!.sequence).toBe(F + insert + reverseComplement(Rv));
  });

  it("anchors 5'-tailed primers at their 3' end and copies the tails in", () => {
    const tailF = "CCGGAATTC"; // EcoRI site with a clamp
    const tailR = "TAATACGACTCACTATAGGG"; // T7 promoter
    const insert = randomSeq(150, 11);
    const t =
      randomSeq(300) + F + insert + reverseComplement(Rv) + randomSeq(300, 5);
    const primers = [tailF + F, tailR + Rv];
    const sites = findBindingSites(t, primers, DEFAULT_SALT);
    const f = sites.find((s) => s.primer === 0 && s.strand === "+")!;
    const r = sites.find((s) => s.primer === 1 && s.strand === "-")!;
    expect(f.mismatches).toBe(0);
    expect(r.mismatches).toBe(0);
    expect(f.tail).toBeGreaterThan(0);
    expect(f.tail + f.end - f.start).toBe(primers[0]!.length);
    expect(r.tail + r.end - r.start).toBe(primers[1]!.length);
    const [p] = predictProducts(t, primers, sites);
    expect(p!.kind).toBe("target");
    expect(p!.length).toBe(primers[0]!.length + 150 + primers[1]!.length);
    expect(p!.sequence).toBe(
      primers[0]! + insert + reverseComplement(primers[1]!),
    );
  });

  it("still counts internal mismatches rather than truncating at them", () => {
    // one mismatch 10 nt from the 3' end: the full primer pairs, with 1 mismatch
    const site = F.slice(0, 13) + (F[13] === "A" ? "C" : "A") + F.slice(14);
    const t = randomSeq(200) + site + randomSeq(200, 2);
    const s = findBindingSites(t, [F], DEFAULT_SALT).find(
      (x) => x.strand === "+" && x.end === 224,
    )!;
    expect(s).toMatchObject({ start: 200, tail: 0, mismatches: 1 });
    expect(s.mismatchFrom3).toEqual([10]);
  });

  it("predicts a product across the origin of a circular template", () => {
    const left = randomSeq(400, 12);
    const right = randomSeq(400, 13);
    // forward site near the end, reverse site near the start
    const t = reverseComplement(Rv) + left + F + right;
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT, {
      circular: true,
    });
    const products = predictProducts(t, [F, Rv], sites, { circular: true });
    const target = products.find((p) => p.kind === "target")!;
    expect(target.length).toBe(F.length + right.length + Rv.length);
    expect(target.sequence).toBe(F + right + reverseComplement(Rv));
  });

  it("finds no product on a linear template when the sites face away", () => {
    const t = reverseComplement(Rv) + randomSeq(400, 12) + F;
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT);
    expect(
      predictProducts(t, [F, Rv], sites).filter((p) => p.kind === "target"),
    ).toEqual([]);
  });

  it("predicts single-primer products from inverted repeats", () => {
    const t =
      randomSeq(200) +
      F +
      randomSeq(300, 21) +
      reverseComplement(F) +
      randomSeq(200, 22);
    const sites = findBindingSites(t, [F, Rv], DEFAULT_SALT);
    const p = predictProducts(t, [F, Rv], sites);
    expect(
      p.some(
        (x) =>
          x.fwd.primer === 0 && x.rev.primer === 0 && x.kind === "off-target",
      ),
    ).toBe(true);
  });

  for (const ex of EXAMPLES) {
    it(`example ${ex.id}: single ${ex.expectedProductBp} bp product`, () => {
      const t = parseSequence(ex.template).seq;
      const primers = [ex.forward, ex.reverse];
      const sites = findBindingSites(t, primers, DEFAULT_SALT);
      const products = predictProducts(t, primers, sites);
      const targets = products.filter((p) => p.kind === "target");
      expect(targets).toHaveLength(1);
      expect(targets[0]!.length).toBe(ex.expectedProductBp);
    });
  }
});
