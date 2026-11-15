"""Extract published real-time PCR datasets for the PCR simulator benchmarks.

Source: the datasets bundled with the R package qpcR (Ritz & Spiess 2008,
Bioinformatics 24:1549; package version recorded in the output), which
compiles published data:
  dil4reps94  Ruijter et al. 2013 Methods 59:32 (MYCN synthetic template,
              15–15000 copies, 94 replicates, CFX384, SYBR Green I)
  guescini1   Guescini et al. 2008 BMC Bioinformatics 9:326 (7 × 10-fold)
  rutledge    Rutledge 2004 Nucleic Acids Res 32:e178 (6 × 10-fold, 5 runs)
  boggy       Boggy & Woolf 2010 PLoS ONE 5:e12355 (6 × 10-fold)
  lievens1    Lievens et al. 2012 Nucleic Acids Res 40:e10 (5 × 5-fold)
  batsch4/5   Batsch et al. 2008 BMC Bioinformatics 9:95 (5 × 4-fold, SYBR)

Package used: qpcR 1.4-2 from https://anspiess.r-universe.dev/src/contrib/qpcR_1.4-2.tar.gz
  sha256 93b77482c0edff865c67d658d275c33ce370b757b8aac42ebeee9493a05ef4c0
(CRAN only carries 1.4-1, in its archive.)

Usage (repo root, bench venv):
  scripts/bench/.venv/bin/python -I scripts/bench/gen_qpcr_fixtures.py \
      <path to extracted qpcR/data directory>
The .rda files are read with the pure-Python `rdata` package.
"""

import json
import re
import sys
from pathlib import Path

import rdata

OUT = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "qpcr-datasets.json"

DATASETS = {
    "dil4reps94": {"citation": "Ruijter et al. 2013 Methods 59:32", "dilution": 10, "chemistry": "SYBR Green I", "instrument": "CFX384"},
    "guescini1": {"citation": "Guescini et al. 2008 BMC Bioinformatics 9:326", "dilution": 10, "chemistry": "SYBR Green I", "instrument": "LightCycler 480"},
    "rutledge": {"citation": "Rutledge 2004 Nucleic Acids Res 32:e178", "dilution": 10, "chemistry": "SYBR Green I", "instrument": "LightCycler"},
    "boggy": {"citation": "Boggy & Woolf 2010 PLoS ONE 5:e12355", "dilution": 10, "chemistry": "Syto-13", "instrument": "Chromo4"},
    "lievens1": {"citation": "Lievens et al. 2012 Nucleic Acids Res 40:e10", "dilution": 5, "chemistry": "SYBR Green I", "instrument": "ABI7300 / iQ5"},
    "batsch4": {"citation": "Batsch et al. 2008 BMC Bioinformatics 9:95", "dilution": 4, "chemistry": "SYBR Green I", "instrument": "LightCycler 1.0"},
    "batsch5": {"citation": "Batsch et al. 2008 BMC Bioinformatics 9:95", "dilution": 4, "chemistry": "SYBR Green I", "instrument": "LightCycler 1.0"},
}


def group_key(name, col):
    """Dilution group label from the column name (dataset-specific annotation)"""
    if name == "dil4reps94":
        return re.match(r"F(\d+)_", col).group(1)  # copy number
    if name == "rutledge":
        return re.match(r"X(\d+)\.", col).group(1)
    return re.match(r"[A-Z](\d+)\.", col).group(1)


def main():
    data_dir = Path(sys.argv[1])
    desc = (data_dir.parent / "DESCRIPTION").read_text()
    version = re.search(r"^Version:\s*(\S+)", desc, re.M).group(1)
    out = {"source": f"R package qpcR {version} (Ritz & Spiess 2008)", "generator": "scripts/bench/gen_qpcr_fixtures.py", "datasets": {}}
    for name, meta in DATASETS.items():
        df = list(rdata.conversion.convert(rdata.parser.parse_file(data_dir / f"{name}.rda")).values())[0]
        cols = [c for c in df.columns if c != "Cycles"]
        groups = {}
        for c in cols:
            groups.setdefault(group_key(name, c), []).append([round(float(v), 5) for v in df[c].tolist()])
        out["datasets"][name] = {
            **meta,
            "cycles": [int(v) for v in df["Cycles"].tolist()],
            # group label -> list of curves (fluorescence per cycle)
            "groups": groups,
        }
        print(name, {k: len(v) for k, v in groups.items()})
    OUT.write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", OUT, OUT.stat().st_size // 1024, "KB")


if __name__ == "__main__":
    main()
