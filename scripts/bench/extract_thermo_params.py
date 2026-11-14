"""Extract the SantaLucia & Hicks (2004) nearest-neighbour parameter set from
Primer3's parameter files into utils/pcr/thermo/params2004.ts.

The numbers are published experimental parameters (SantaLucia & Hicks 2004,
Annu Rev Biophys Biomol Struct 33:415, and the primary papers it compiles);
Primer3's primer3_config/ files are used as a convenient machine-readable
transcription. Keys are taken from primer3_config/interpretations/ and the
values from the raw files; for every table the script checks that the two
agree up to one constant scale factor, which guards against misreading the
file order.

Run from the repo root with the bench venv (see gen_tm_fixtures.py).
"""

import math
from pathlib import Path

import primer3

CFG = Path(primer3.__file__).parent / "src" / "libprimer3" / "primer3_config"
INT = CFG / "interpretations"
OUT = Path(__file__).resolve().parents[2] / "utils" / "pcr" / "thermo" / "params2004.ts"


def raw_values(name):
    vals = []
    for line in (CFG / name).read_text().split("\n"):
        line = line.strip()
        if not line:
            continue
        vals.append(math.inf if line == "inf" else float(line))
    return vals


def keyed(name):
    out = []
    for line in (INT / name).read_text().split("\n"):
        line = line.strip()
        if not line or line.startswith("/*"):
            continue
        k, v = line.split()
        out.append((k, math.inf if v == "inf" else float(v)))
    return out


def zip_checked(raw_name, int_name):
    raw = raw_values(raw_name)
    keys = keyed(int_name)
    assert len(raw) == len(keys), (raw_name, len(raw), len(keys))
    # The readable files are only used for keys. They contain a few typos
    # (e.g. sign of AG_TT dH in stackmm), so require that the scale factor
    # holds for at least 95 % of entries rather than all of them; the raw
    # values are authoritative and are checked for symmetry separately.
    ratios = [round(r / k, 6) for (_, k), r in zip(keys, raw) if math.isfinite(r) and math.isfinite(k) and k != 0 and r != 0]
    if ratios:
        top = max(set(ratios), key=ratios.count)
        assert ratios.count(top) >= 0.95 * len(ratios), (raw_name, set(ratios))
    # Report (do not fail on) finite raw values where the readable file says
    # "not allowed"; entries are kept only if both dH and dS are finite.
    for (key, k), r in zip(keys, raw):
        if not math.isfinite(k) and math.isfinite(r):
            print(f"note: {raw_name} {key} finite in raw file only ({r})")
    return [(key, r) for (key, _), r in zip(keys, raw)]


def table(name):
    """2x2 table: dH (cal) + dS (cal/K) -> {key: [dH kcal, dS]} for finite entries"""
    dh = dict(zip_checked(f"{name}.dh", f"{name}_i.dh"))
    ds_name = "tstack_tm_inf" if name == "tstack" else name
    ds = dict(zip_checked(f"{ds_name}.ds", f"{ds_name}_i.ds"))
    out = {}
    for k in dh:
        if math.isfinite(dh[k]) and math.isfinite(ds[k]):
            out[k] = [round(dh[k] / 1000, 4), round(ds[k], 4)]
    return out


def stackmm():
    dh = dict(zip_checked("stackmm.dh", "stackmm_i_mm.dh"))
    ds = dict(zip_checked("stackmm.ds", "stackmm_i_mm.ds"))
    return {k: [round(dh[k] / 1000, 4), round(ds[k], 4)] for k in dh if math.isfinite(dh[k]) and math.isfinite(ds[k])}


def dangles():
    dh = zip_checked("dangle.dh", "dangle_i.dh")
    ds = zip_checked("dangle.ds", "dangle_i.ds")
    d3, d5 = {}, {}
    for (k, h), (k2, s) in zip(dh, ds):
        assert k == k2
        if not (math.isfinite(h) and math.isfinite(s)):
            continue
        (d3 if len(k.split("_")[0]) == 2 else d5)[k] = [round(h / 1000, 4), round(s, 4)]
    return d3, d5


def loops():
    def read(name):
        rows = []
        for line in (CFG / name).read_text().split("\n"):
            parts = line.split()
            if len(parts) == 4:
                rows.append([math.inf if p == "inf" else float(p) for p in parts[1:]])
        return rows
    ds, dh = read("loops.ds"), read("loops.dh")
    out = {"internal": [], "bulge": [], "hairpin": []}
    for r_s, r_h in zip(ds, dh):
        for col, kind in enumerate(["internal", "bulge", "hairpin"]):
            s, h = r_s[col], r_h[col]
            # -1 / inf mark sizes that are not allowed
            ok = math.isfinite(h) and math.isfinite(s) and s != -1.0
            out[kind].append([round(h / 1000, 4), round(s, 4)] if ok else None)
    return out



def check_symmetric(name, t):
    """XY_ZW and WZ_YX describe the same duplex read from the other strand"""
    for k, v in t.items():
        top, bot = k.split("_")
        mirror = bot[::-1] + "_" + top[::-1]
        if mirror in t:
            assert t[mirror] == v, (name, k, v, mirror, t[mirror])


def ts(obj):
    import json
    return json.dumps(obj, separators=(",", ":")).replace("null", "null")


def main():
    stack = table("stack")
    mm = stackmm()
    for name, t in [("stack", stack), ("stackmm", mm)]:
        check_symmetric(name, t)
    d3, d5 = dangles()
    body = f"""// =============================================================================
// GENERATED by scripts/bench/extract_thermo_params.py — do not edit by hand.
//
// DNA nearest-neighbour parameters of SantaLucia & Hicks (2004) Annu Rev
// Biophys Biomol Struct 33:415–440, which compiles: Watson–Crick stacks
// (SantaLucia 1998), internal single mismatches (Allawi & SantaLucia
// 1997–1998; Peyret et al. 1999), dangling ends (Bommarito et al. 2000),
// terminal mismatches, and hairpin / bulge / internal loop parameters.
// Machine-readable transcription taken from Primer3 {primer3.__version__}
// (primer3_config/), Untergasser et al. 2012 Nucleic Acids Res 40:e115.
//
// Units: ΔH kcal/mol, ΔS cal/(K·mol), at 1 M NaCl.
// Key conventions (top strand 5'→3', bottom strand written 3'→5' below it):
//   STACK, STACK_MM, TSTACK, TSTACK2: "XY_ZW" = 5'-XY-3' / 3'-ZW-5'
//     (X faces Z, Y faces W). TSTACK is used for terminal mismatches inside
//     internal loops, TSTACK2 for hairpin loops and duplex ends.
//   DANGLE3: "XD_Y" = 5'-XD-3' / 3'-Y-5'  (D dangles off the top 3' end)
//   DANGLE5: "X_YD" = 5'-X-3' / 3'-YD-5'  (D dangles off the bottom 5' end)
//   LOOPS.*[n − 1]: loop of n unpaired nucleotides (null = not allowed)
//
// Tetraloop / triloop bonuses are NOT exported: Primer3's tetraloop.ds values
// (e.g. −650, +1610) are not in cal/(K·mol) like every other table, and we
// do not guess their units.
// =============================================================================

export type HS = readonly [number, number];

export const STACK: Record<string, HS> = {ts(stack)};

export const STACK_MM: Record<string, HS> = {ts(mm)};

export const TSTACK: Record<string, HS> = {ts(table("tstack"))};

export const TSTACK2: Record<string, HS> = {ts(table("tstack2"))};

export const DANGLE3: Record<string, HS> = {ts(d3)};

export const DANGLE5: Record<string, HS> = {ts(d5)};

export const LOOPS: {{ internal: (HS | null)[]; bulge: (HS | null)[]; hairpin: (HS | null)[] }} = {ts(loops())};
"""
    OUT.write_text(body)
    print(f"wrote {OUT}: stack {len(stack)}, dangle3 {len(d3)}, dangle5 {len(d5)}")


if __name__ == "__main__":
    main()
