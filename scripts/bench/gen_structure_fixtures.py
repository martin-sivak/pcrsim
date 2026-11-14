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


def main():
    rows = {
        "hairpin": [{"seq": s, "dG": dg(primer3.calc_hairpin(s, **KW))} for s in SEQS],
        "homodimer": [{"seq": s, "dG": dg(primer3.calc_homodimer(s, **KW))} for s in SEQS],
        "heterodimer": [
            {"a": a, "b": b, "dG": dg(primer3.calc_heterodimer(a, b, **KW))} for a, b in PAIRS
        ],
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
