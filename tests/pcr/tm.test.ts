import { describe, expect, it } from "vitest";
import reference from "../fixtures/tm-reference.json";
import {
  DEFAULT_SALT,
  fractionBound,
  freeMg,
  nnParams,
  primerTm,
  tmFromParams,
  type SaltConditions,
} from "../../utils/pcr/thermo/nn";

type Row = (typeof reference.rows)[number];
const cond = (r: Row, method: SaltConditions["method"]): SaltConditions => ({
  monovalentMm: r.monovalentMm,
  mgMm: r.mgMm,
  dntpMm: r.dntpMm,
  oligoNm: r.oligoNm,
  method,
});

function errors(method: "santalucia1998" | "owczarzy2008") {
  const key = method === "santalucia1998" ? "primer3" : "owczarzy2008";
  return reference.rows.map((r) =>
    Math.abs(tmFromParams(nnParams(r.seq), cond(r, method)) - r[key]),
  );
}

describe("nearest-neighbour parameters", () => {
  it("sums SantaLucia 1998 stacks and initiation", () => {
    // CG stack (−10.6, −27.2) + 2 × GC init (0.1, −2.8), self-complementary
    const p = nnParams("CG");
    expect(p.dH).toBeCloseTo(-10.4, 6);
    expect(p.dS).toBeCloseTo(-27.2 - 5.6 - 1.4, 6);
    expect(p.selfComplementary).toBe(true);
  });

  it("is identical for a sequence and its reverse complement", () => {
    const a = nnParams("AGCGGATAACAATTTCACACAGGA");
    const b = nnParams("TCCTGTGTGAAATTGTTATCCGCT");
    expect(a.dH).toBeCloseTo(b.dH, 6);
    expect(a.dS).toBeCloseTo(b.dS, 6);
  });
});

describe("Tm vs Primer3 (SantaLucia salt, von Ahsen Mg)", () => {
  it(`matches ${reference.rows.length} reference values within 0.01 °C`, () => {
    const e = errors("santalucia1998");
    expect(Math.max(...e)).toBeLessThan(0.01);
  });
});

describe("Tm vs Biopython (Owczarzy 2008 Mg2+ correction)", () => {
  it(`matches ${reference.rows.length} reference values within 0.01 °C`, () => {
    const e = errors("owczarzy2008");
    expect(Math.max(...e)).toBeLessThan(0.01);
  });
});

describe("salt behaviour", () => {
  it("Tm rises with Mg2+ and falls when dNTPs chelate it", () => {
    const s = "CATGTACGTTGCTATCCAGGC";
    const base = { ...DEFAULT_SALT, dntpMm: 0 };
    const lo = primerTm(s, { ...base, mgMm: 0.5 });
    const hi = primerTm(s, { ...base, mgMm: 3 });
    const chelated = primerTm(s, { ...base, mgMm: 3, dntpMm: 2 });
    expect(hi).toBeGreaterThan(lo);
    expect(chelated).toBeLessThan(hi);
  });

  it("free Mg2+ is below total and positive", () => {
    const f = freeMg(1.5e-3, 0.8e-3);
    expect(f).toBeGreaterThan(0);
    expect(f).toBeLessThan(0.7e-3 + 1e-4);
  });
});

describe("DMSO", () => {
  it("lowers Tm by 0.75 °C per percent (von Ahsen 2001)", () => {
    const s = "CATGTACGTTGCTATCCAGGC";
    expect(
      primerTm(s, DEFAULT_SALT) - primerTm(s, { ...DEFAULT_SALT, dmsoPct: 5 }),
    ).toBeCloseTo(3.75, 6);
  });
});

describe("fraction bound", () => {
  it("is high below Tm and low well above it", () => {
    const p = nnParams("CATGTACGTTGCTATCCAGGC");
    const tm = tmFromParams(p, DEFAULT_SALT);
    const C = DEFAULT_SALT.oligoNm * 1e-9;
    expect(fractionBound(p, tm - 10, DEFAULT_SALT, C)).toBeGreaterThan(0.95);
    expect(fractionBound(p, tm + 10, DEFAULT_SALT, C)).toBeLessThan(0.05);
  });
});

describe("Primer3 Mg2+ convention is not overridden", () => {
  it("a supplied equilibrium free Mg2+ does not change the primer3-mode Na+ equivalent", async () => {
    const { sodiumEquivalent, freeMg } = await import(
      "../../utils/pcr/thermo/nn"
    );
    const base = { monovalentMm: 50, mgMm: 0.8, dntpMm: 0.8, oligoNm: 250 };
    const kinetic = { ...base, mgFreeMm: freeMg(0.8e-3, 0.8e-3) * 1000 };
    expect(sodiumEquivalent(kinetic, "primer3")).toBe(
      sodiumEquivalent(base, "primer3"),
    );
    expect(sodiumEquivalent(kinetic, "equilibrium")).toBeCloseTo(
      sodiumEquivalent(base, "equilibrium"),
      12,
    );
  });
});
