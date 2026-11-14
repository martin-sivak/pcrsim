"""Reference hairpin / dimer ΔG from Primer3's thermodynamic alignment (thal).

Run like gen_tm_fixtures.py. Conditions: 50 mM monovalent, 1.5 mM Mg2+,
0.6 mM dNTP, 50 nM oligo, 37 °C (Primer3 defaults).
"""

import json
from pathlib import Path

import primer3

OUT = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "structure-reference.json"
KW = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=50, temp_c=37)

SEQS = [
    "CATGTACGTTGCTATCCAGGC",
    "CTCCTTAATGTCACGCACGAT",
    "GGAGCGAGATCCCTCCAAAAT",
    "GGCTGTTGTCATACTTCTCATGG",
    "GAATTCGCGGCCGCGAATTC",      # palindrome: strong self-dimer, hairpin
    "ACGTCGACGTTTTTACGTCGACGT",  # designed hairpin
    "AGCTAGCTAGCTAGCTAGCT",      # repeat
    "TTTTTTTTTTTTTTTTTTTT",
    "GCGCGCGCATATATATGCGC",
    "ATGCCGGCATTTTTTTTTTT",
]
PAIRS = [
    ("CATGTACGTTGCTATCCAGGC", "CTCCTTAATGTCACGCACGAT"),
    ("GGAGCGAGATCCCTCCAAAAT", "GGCTGTTGTCATACTTCTCATGG"),
    ("ACGTACGTAAACCCGGGTTT", "TTTAAACCCGGGTTTACGTA"),
    ("GATCCAGTACGTAGCTAGCC", "ATCGGCTAGCTACG"),
]


def dg(r):
    return round(r.dg / 1000, 3) if r.structure_found else None


def tm(r):
    return round(r.tm, 3) if r.structure_found else None


def random_primers(n, seed=2004):
    import random
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        length = rng.randint(18, 30)
        out.append("".join(rng.choice("ACGT") for _ in range(length)))
    return out


def with_mismatch(seq, rng):
    """Complement-site partner with 1-3 substitutions, for mismatch-parameter checks"""
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    rc = [comp[c] for c in reversed(seq)]
    for _ in range(rng.randint(1, 3)):
        k = rng.randrange(2, len(rc) - 2)
        rc[k] = rng.choice([b for b in "ACGT" if b != rc[k]])
    return "".join(rc)


def main():
    import random
    rng = random.Random(7)
    seqs = SEQS + random_primers(50)
    pairs = PAIRS + list(zip(seqs[10:35], seqs[35:60]))
    mismatched = [(s, with_mismatch(s, rng)) for s in random_primers(40, seed=1999)]
    def row_h(s):
        r = primer3.calc_hairpin(s, **KW)
        return {"seq": s, "dG": dg(r), "tm": tm(r)}
    def row_d(a, b):
        r = primer3.calc_heterodimer(a, b, **KW)
        return {"a": a, "b": b, "dG": dg(r), "tm": tm(r)}
    rows = {
        "hairpin": [row_h(s) for s in seqs],
        "homodimer": [dict(row_d(s, s), seq=s) for s in seqs],
        "heterodimer": [row_d(a, b) for a, b in pairs],
        # near-complementary duplexes: tests mismatch / dangling-end parameters
        "mismatched": [row_d(a, b) for a, b in mismatched],
    }
    OUT.write_text(json.dumps({
        "generator": "scripts/bench/gen_structure_fixtures.py",
        "primer3_py": primer3.__version__,
        "conditions": KW,
        **rows,
    }, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
