"""Shared paths, library metadata and helpers for the reanalysis scripts.

Every input is openly licensed or unrestricted: NCBI SRA reads and metadata, the authors'
Zenodo record (CC BY 4.0), UniProt (CC BY 4.0) and NCBI GenBank/BLAST. Nothing from the
preprint or its supplement is used.
"""
import json
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
READS = DATA / "reads"
DERIVED = DATA / "derived"
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
SEQS = RESULTS / "sequences"
for p in (RAW, READS, DERIVED, TABLES, FIGURES, SEQS):
    p.mkdir(parents=True, exist_ok=True)

BIOPROJECT = "PRJNA1476717"
ZENODO_RECORD = "20869403"
SPECIES_CODE = {"P. subcurvata": "psub", "S. hyperborea": "shyp"}
TREATMENTS = ["Blue, low Fe", "Blue, high Fe", "Green, low Fe", "Green, high Fe"]
UA = {"User-Agent": "Psubcurvata-rhodopsin-preprint-review (Arcadia Science)"}


def libraries():
    """Library table written by 00_download_data.py from the SRA experiment titles."""
    p = TABLES / "libraries.csv"
    if not p.exists():
        raise SystemExit(f"Missing {p}. Run scripts/00_download_data.py first.")
    return pd.read_csv(p)


def reads_path(lib):
    return READS / f"{lib}.fa"


def read_fasta(path, keep=None):
    """Read a FASTA file into {id: sequence}; keep, if given, is a set of ids to retain."""
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf)
    return seqs


def contig_of(orf_id):
    """ORF ids in the Zenodo files are <contig>_<n>, e.g. k123_128084_2 is on contig k123_128084."""
    return orf_id.rsplit("_", 1)[0]


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1))
