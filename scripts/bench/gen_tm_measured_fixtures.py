"""Measured DNA duplex melting temperatures for the primer-Tm benchmark.

Source: Supporting Information Tables S1–S3 of Khandelwal & Bhyravabhotla
(2010) PLoS ONE 5:e12433 (CC BY). S1 + S2 are the benchmark compiled by
Panjkovich & Melo (2005) Bioinformatics 21:711 from UV-melting studies
(Owczarzy et al. 2004 and others); S3 holds 15-mers from Owczarzy et al.
(2004) Biochemistry 43:3537. Each record: length, [Na+] (M), total strand
concentration (M), sequence, measured Tm (°C).

The .doc tables are converted to text first. macOS:
  for f in pone.0012433.s007 pone.0012433.s008 pone.0012433.s009; do
    textutil -convert txt -output "$f.txt" "$f.doc"; done
elsewhere (LibreOffice):
  soffice --headless --convert-to "txt:Text (encoded):UTF8" pone.0012433.s00[789].doc
Excluded records keep their salt, concentration and Tm so they can be
re-examined.
then (repo root, bench venv):
  scripts/bench/.venv/bin/python -I scripts/bench/gen_tm_measured_fixtures.py \
      <directory with the .txt files>
"""

import json
import re
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "tm-measured.json"
FILES = {"S1": "pone.0012433.s007.txt", "S2": "pone.0012433.s008.txt", "S3": "pone.0012433.s009.txt"}
EXCLUDED = []
NUM = re.compile(r"^-?\d+(\.\d+)?([eE]-?\d+)?$")


def parse(path, table):
    lines = [l.strip() for l in Path(path).read_text(encoding="utf-8", errors="replace").splitlines()]
    lines = [l for l in lines if l]
    rows = []
    for i, l in enumerate(lines):
        if not re.fullmatch(r"[ACGT]{8,}", l):
            continue
        length, na, conc = lines[i - 3], lines[i - 2], lines[i - 1]
        tm = lines[i + 1]
        if not all(NUM.match(x) for x in (length, na, conc, tm)):
            raise ValueError(f"{table}: unexpected layout near {l!r}: {lines[i-3:i+2]}")
        if int(length) != len(l):
            # inconsistent record in the source table: excluded, not guessed
            print(f"  excluded ({table}): stated length {length} but {l} has {len(l)} nt")
            EXCLUDED.append({"table": table, "seq": l, "statedLength": int(length),
                             "naM": float(na), "ctM": float(conc), "tm": float(tm)})
            continue
        rows.append({"table": table, "seq": l, "naM": float(na), "ctM": float(conc), "tm": float(tm)})
    return rows


def main():
    src = Path(sys.argv[1])
    rows = []
    for table, name in FILES.items():
        r = parse(src / name, table)
        print(table, len(r), "records")
        rows += r
    # the same measurement can appear in more than one table
    seen = set()
    unique = []
    for r in rows:
        key = (r["seq"], r["naM"], r["ctM"], r["tm"])
        if key in seen:
            continue
        seen.add(key)
        unique.append(r)
    OUT.write_text(json.dumps({
        "source": "Khandelwal & Bhyravabhotla 2010 PLoS ONE 5:e12433, Tables S1–S3 (CC BY)",
        "generator": "scripts/bench/gen_tm_measured_fixtures.py",
        "excluded": EXCLUDED,
        "rows": unique,
    }, indent=0) + "\n")
    print(f"{len(rows)} records, {len(unique)} unique, {len({r['seq'] for r in unique})} sequences ->", OUT)


if __name__ == "__main__":
    main()
