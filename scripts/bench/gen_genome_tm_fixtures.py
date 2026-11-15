"""Measured melting temperatures of genomic DNA, for the long-DNA melting
benchmark, and a fetcher for the genome sequences.

Values transcribed from Tables 3 and 4 of Khandelwal & Bhyravabhotla (2010)
PLoS ONE 5:e12433 (CC BY), which compile measurements from:
  [49] Mandel et al. 1970 J Bacteriol 101:333
  [50] Owen & Jackman 1982 J Gen Microbiol 128:2945
  [12] Blake 1987 Biopolymers 26:1063
  [13] Ussery 2001, DNA denaturation (Academic Press)
  [20] Schildkraut & Lifson 1965 Biopolymers 3:195 (E. coli salt series)
Accessions are as listed in that paper (e.g. NC_004343 is Leptospira
interrogans chromosome II; the yeast value is for all 16 chromosomes).

Usage (repo root):
  python3 -I scripts/bench/gen_genome_tm_fixtures.py            # write fixture
  python3 -I scripts/bench/gen_genome_tm_fixtures.py --fetch    # also download
      genomes (~80 MB, NCBI E-utilities) into scripts/bench/.cache/genomes
"""

import hashlib
import json
import sys
import time
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "fixtures" / "genome-tm.json"
CACHE = ROOT / "scripts" / "bench" / ".cache" / "genomes"

YEAST = [f"NC_{n:06d}" for n in range(1133, 1149)]

# (organism, accessions, [Na+] M, measured Tm °C, source ref)
ROWS = [
    ("Cytophaga hutchinsonii", ["NC_008255"], 0.016, 70.2, "Mandel 1970"),
    ("Lactobacillus acidophilus", ["NC_006814"], 0.016, 67.9, "Mandel 1970"),
    ("Lactobacillus bulgaricus", ["NC_008054"], 0.016, 74.9, "Mandel 1970"),
    ("Lactobacillus fermentum", ["NC_010610"], 0.016, 75.6, "Mandel 1970"),
    ("Leptospira interrogans (chr. II)", ["NC_004343"], 0.016, 68.4, "Mandel 1970"),
    ("Leptospira borgpetersenii", ["NC_008508"], 0.016, 72.4, "Mandel 1970"),
    ("Mycoplasma arthritidis", ["NC_011025"], 0.016, 65.9, "Mandel 1970"),
    ("Micrococcus luteus", ["NC_012803"], 0.016, 84.9, "Mandel 1970"),
    ("Nitrobacter winogradskyi", ["NC_007406"], 0.016, 81.0, "Mandel 1970"),
    ("Pseudoalteromonas atlantica", ["NC_008228"], 0.016, 71.2, "Mandel 1970"),
    ("Burkholderia (Pseudomonas) pseudomallei", ["NC_006350"], 0.016, 84.3, "Mandel 1970"),
    ("Stenotrophomonas maltophilia", ["NC_010943"], 0.016, 83.1, "Mandel 1970"),
    ("Pseudomonas fluorescens", ["NC_004129"], 0.016, 80.1, "Mandel 1970"),
    ("Shewanella putrefaciens", ["NC_009438"], 0.016, 73.2, "Owen & Jackman 1982"),
    ("Bacillus subtilis", ["NC_000964"], 0.0732, 82.1, "Blake 1987"),
    ("Clostridium perfringens", ["NC_003366"], 0.0732, 75.1, "Blake 1987"),
    ("Micrococcus luteus", ["NC_012803"], 0.0732, 94.5, "Blake 1987"),
    ("Pseudomonas fluorescens", ["NC_004129"], 0.0732, 89.8, "Blake 1987"),
    ("Bacillus subtilis", ["NC_000964"], 0.15, 87.0, "Ussery 2001"),
    ("Deinococcus radiodurans", ["NC_001263"], 0.15, 97.0, "Ussery 2001"),
    ("Mycobacterium leprae", ["NC_002677"], 0.15, 93.0, "Ussery 2001"),
    ("Saccharomyces cerevisiae (16 chromosomes)", YEAST, 0.15, 82.5, "Ussery 2001"),
    ("Ureaplasma urealyticum", ["NC_011374"], 0.15, 78.0, "Ussery 2001"),
    # Table 4: E. coli K-12 (NC_000913) at several Na+
    ("Escherichia coli", ["NC_000913"], 0.015, 70.7, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.016, 75.7, "Mandel 1970"),
    ("Escherichia coli", ["NC_000913"], 0.0732, 85.7, "Blake 1987"),
    ("Escherichia coli", ["NC_000913"], 0.075, 83.3, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.01, 68.7, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.02, 73.4, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.035, 77.1, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.05, 80.0, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.1, 86.5, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.12, 86.0, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.195, 88.7, "Schildkraut & Lifson 1965"),
    ("Escherichia coli", ["NC_000913"], 0.6, 93.9, "Schildkraut & Lifson 1965"),
]


# Accession versions and sequence checksums of the genomes behind the
# published numbers (scripts/bench/genome-sources.json): fetching a newer
# version, or a corrupted download, fails loudly instead of shifting results.
SOURCES = json.loads((Path(__file__).parent / "genome-sources.json").read_text())


def verify(acc, path):
    lines = path.read_text().splitlines()
    seq = "".join(l.strip() for l in lines[1:]).upper()
    want = SOURCES[acc]
    got = hashlib.sha256(seq.encode()).hexdigest()
    if got != want["sha256"] or len(seq) != want["length"]:
        raise RuntimeError(f"{acc}: sequence differs from {want['version']} (sha256 {got})")


def fetch(acc):
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / f"{acc}.fa"
    if not (path.exists() and path.stat().st_size > 1000):
        version = SOURCES[acc]["version"]
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={version}&rettype=fasta&retmode=text"
        # curl uses the system trust store (python.org builds may lack CA certs)
        data = subprocess.run(["curl", "-sSfL", "-m", "300", url], check=True, capture_output=True).stdout
        if not data.startswith(b">"):
            raise RuntimeError(f"{acc}: not FASTA")
        path.write_bytes(data)
        print(f"  {version}: {len(data) // 1024} KB")
        time.sleep(0.4)  # NCBI asks for ≤ 3 requests/s without an API key
    verify(acc, path)


def main():
    rows = [
        {"organism": o, "accessions": a, "naM": na, "tm": tm, "source": src}
        for o, a, na, tm, src in ROWS
    ]
    OUT.write_text(json.dumps({
        "source": "Khandelwal & Bhyravabhotla 2010 PLoS ONE 5:e12433, Tables 3–4 (CC BY), transcribed",
        "generator": "scripts/bench/gen_genome_tm_fixtures.py",
        "rows": rows,
    }, indent=1) + "\n")
    print(f"wrote {len(rows)} rows to {OUT}")
    if "--fetch" in sys.argv:
        for acc in sorted({a for r in rows for a in r["accessions"]}):
            fetch(acc)


if __name__ == "__main__":
    main()
