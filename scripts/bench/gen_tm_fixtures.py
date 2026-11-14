"""Generate reference Tm values for the PCR simulator's unit tests.

Two independent references:
  - Primer3 (primer3-py, libprimer3 oligotm.c) with its default settings:
    SantaLucia 1998 NN, SantaLucia salt correction, von Ahsen Mg2+ conversion.
  - Biopython Bio.SeqUtils.MeltingTemp.Tm_NN with the SantaLucia 1998 table
    (DNA_NN3) and Owczarzy 2008 Mg2+ correction (saltcorr=7).

Usage (from the repo root):
  python3 -m venv scripts/bench/.venv
  scripts/bench/.venv/bin/pip install -r scripts/bench/requirements.txt
  scripts/bench/.venv/bin/python -I scripts/bench/gen_tm_fixtures.py
"""

import json
import random
import sys
from pathlib import Path

import primer3
from Bio.SeqUtils import MeltingTemp as mt

OUT = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "tm-reference.json"

# Widely used published primers (sequence only; Tm is recomputed here)
NAMED = [
    ("M13 fwd (-20)", "GTAAAACGACGGCCAGT"),
    ("M13 rev", "CAGGAAACAGCTATGAC"),
    ("T7 promoter", "TAATACGACTCACTATAGGG"),
    ("SP6", "ATTTAGGTGACACTATAG"),
    ("ACTB fwd (PrimerBank)", "CATGTACGTTGCTATCCAGGC"),
    ("ACTB rev (PrimerBank)", "CTCCTTAATGTCACGCACGAT"),
    ("GAPDH fwd (PrimerBank)", "GGAGCGAGATCCCTCCAAAAT"),
    ("GAPDH rev (PrimerBank)", "GGCTGTTGTCATACTTCTCATGG"),
    ("16S 27F", "AGAGTTTGATCMTGGCTCAG".replace("M", "C")),
    ("16S 1492R", "GGTTACCTTGTTACGACTT"),
]

# Salt/oligo conditions to sweep: (monovalent mM, Mg mM, dNTP mM, oligo nM)
CONDITIONS = [
    (50, 1.5, 0.6, 50),     # Primer3 defaults
    (50, 0.0, 0.0, 250),    # monovalent only
    (50, 2.0, 0.8, 500),    # typical PCR with dNTPs
    (50, 3.0, 0.2, 200),    # Mg-dominated (Owczarzy 2008 R > 6)
    (20, 1.5, 0.8, 250),    # low K+, mixed regime
]


def random_primers(n, seed=1998):
    rng = random.Random(seed)
    out = []
    for i in range(n):
        length = rng.randint(15, 32)
        gc = rng.uniform(0.25, 0.75)
        seq = "".join(
            rng.choice("GC") if rng.random() < gc else rng.choice("AT")
            for _ in range(length)
        )
        out.append((f"random-{i:02d}", seq))
    return out


def main():
    rows = []
    for name, seq in NAMED + random_primers(50):
        for mon, mg, dntp, oligo in CONDITIONS:
            p3 = primer3.calc_tm(
                seq, mv_conc=mon, dv_conc=mg, dntp_conc=dntp, dna_conc=oligo,
                tm_method="santalucia", salt_corrections_method="santalucia",
            )
            bio = mt.Tm_NN(
                seq, nn_table=mt.DNA_NN3, dnac1=oligo / 2, dnac2=oligo / 2,
                Na=mon, Mg=mg, dNTPs=dntp, saltcorr=7 if (mon or mg) else 0,
            )
            rows.append({
                "name": name, "seq": seq,
                "monovalentMm": mon, "mgMm": mg, "dntpMm": dntp, "oligoNm": oligo,
                "primer3": round(p3, 4), "owczarzy2008": round(bio, 4),
            })
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({
        "generator": "scripts/bench/gen_tm_fixtures.py",
        "primer3_py": primer3.__version__,
        "python": sys.version.split()[0],
        "rows": rows,
    }, indent=1) + "\n")
    print(f"wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
