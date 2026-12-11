"""Shared paths, library metadata and helpers for the reanalysis scripts."""
import json
import pickle
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
DERIVED = DATA / "derived"
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
SEQS = RESULTS / "sequences"
for p in (RAW, DERIVED, TABLES, FIGURES, SEQS):
    p.mkdir(parents=True, exist_ok=True)

PREPRINT_DOI = "10.64898/2026.11.24.768933"
ZENODO_RECORD = "20869403"

# Library design from Supplemental Table 1D (three biological replicates per treatment).
PSUB = {
    "B/R, low Fe": ["L_1", "L_3", "L_5"],
    "B/R, high Fe": ["L_2", "L_4", "L_6"],
    "Green, low Fe": ["L_7", "L_9", "L_11"],
    "Green, high Fe": ["L_8", "L_10", "L_12"],
}
SHYP = {
    "B/R, low Fe": ["L_13", "L_15", "L_17"],
    "B/R, high Fe": ["L_14", "L_16", "L_18"],
    "Green, low Fe": ["L_19", "L_21", "L_23"],
    "Green, high Fe": ["L_20", "L_22", "L_24"],
}

# Gene IDs named in the preprint (the paper writes gene_X for the assembly's k123_X ORFs).
GENES = {
    "Ps_PPR1": "k123_128084_2",
    "Ps_PPR2": "k123_140558_3",
    "Sh_PPR": "k123_94996_1",
    "Sh_second_rhodopsin": "k123_112997_2",  # not discussed in the preprint
    "Ps_psbA_BR_contig": "k123_147945_3",
    "Ps_psbA_green_contig": "k123_6632_3",
    "Ps_VDE": "k123_125761_4",
    "Ps_ZEP3": "k123_85222_3",
    "Ps_PPA": "k123_155322_1",
    "Sh_RDH5": "k123_100515_5",
}


def flat(groups):
    return [lib for libs in groups.values() for lib in libs]


def light_sets(groups):
    br = groups["B/R, low Fe"] + groups["B/R, high Fe"]
    g = groups["Green, low Fe"] + groups["Green, high Fe"]
    lo = groups["B/R, low Fe"] + groups["Green, low Fe"]
    hi = groups["B/R, high Fe"] + groups["Green, high Fe"]
    return {"BR": br, "G": g, "lowFe": lo, "highFe": hi}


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


def supplement_workbook():
    """Path of the supplemental-tables workbook, unzipped from the bioRxiv download."""
    z = RAW / "biorxiv" / "media-2.zip"
    out = DERIVED / "supplement"
    hits = [p for p in out.rglob("*.xlsx") if "__MACOSX" not in str(p)] if out.exists() else []
    if not hits:
        if not z.exists():
            raise SystemExit(f"Missing {z}. Run scripts/00_download_data.py first (see its instructions).")
        zipfile.ZipFile(z).extractall(out)
        hits = [p for p in out.rglob("*.xlsx") if "__MACOSX" not in str(p)]
    return hits[0]


def load_tpm(species):
    """Per-gene TPM table (Supplemental Table 1E or 1F), as written by 01_parse_supplement.py."""
    p = DERIVED / f"tpm_{species}.pkl"
    if not p.exists():
        raise SystemExit(f"Missing {p}. Run scripts/01_parse_supplement.py first.")
    return pd.read_pickle(p)


def lineage_group(df):
    """Collapse each gene's EUKulele lineage into five broad groups."""
    lin = df["lineage"].astype(str)
    out = pd.Series("Other / unassigned", index=df.index)
    out[lin.str.contains("Ciliophora")] = "Ciliate"
    out[lin.str.contains("Dinoflagellata")] = "Dinoflagellate (label)"
    out[lin.str.contains("Bacillariophyta")] = "Other diatom"
    out[lin.str.contains("Pseudo-nitzschia")] = "Pseudo-nitzschia"
    return out


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1))


def save_pickle(obj, path):
    with open(path, "wb") as fh:
        pickle.dump(obj, fh)
