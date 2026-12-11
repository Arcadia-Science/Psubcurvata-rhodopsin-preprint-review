"""Download every input the reanalysis uses.

Sources
- bioRxiv supplement of Zepernick et al. (doi 10.64898/2026.11.24.768933):
  media-1.zip (supplemental figures, PDF) and media-2.zip (supplemental tables, XLSX).
  bioRxiv often blocks scripted downloads; if so, download the two files in a browser
  from the preprint's "Supplementary material" tab and put them in data/raw/biorxiv/.
- Zenodo record 20869403 (CC BY 4.0): the authors' per-species coassemblies and ORF proteins.
- UniProt: Salinibacter ruber xanthorhodopsin (Q2S2F8) and green proteorhodopsin EBAC31A08 (Q9F7P4),
  used as numbering references for the rhodopsin alignment.
Raw reads (SRA) and NCBI references are fetched later by 07_sra_18s_check.py and 08_blast_checks.py.
"""
import sys
from pathlib import Path
import hashlib
import json
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import RAW, ZENODO_RECORD

UA = {"User-Agent": "Psubcurvata-rhodopsin-preprint-review (Arcadia Science)"}
BIORXIV = {
    "media-1.zip": "https://www.biorxiv.org/content/biorxiv/early/2026/11/26/2026.11.24.768933/DC1/embed/media-1.zip?download=true",
    "media-2.zip": "https://www.biorxiv.org/content/biorxiv/early/2026/11/26/2026.11.24.768933/DC2/embed/media-2.zip?download=true",
}
UNIPROT = ["Q2S2F8", "Q9F7P4"]


def fetch(url, dest):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as out:
        while chunk := r.read(1 << 20):
            out.write(chunk)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def main():
    # Zenodo: coassemblies and ORF proteins, checked against the record's md5 sums.
    zdir = RAW / "zenodo"
    zdir.mkdir(parents=True, exist_ok=True)
    rec = json.load(urllib.request.urlopen(f"https://zenodo.org/api/records/{ZENODO_RECORD}", timeout=60))
    for f in rec["files"]:
        dest = zdir / f["key"]
        want = f["checksum"].split(":")[1]
        if dest.exists() and md5(dest) == want:
            print("have", dest.name)
            continue
        print("downloading", f["key"], f["size"] // 1_000_000, "MB")
        fetch(f["links"]["self"], dest)
        assert md5(dest) == want, f"md5 mismatch for {dest}"

    # UniProt reference rhodopsins.
    udir = RAW / "uniprot"
    udir.mkdir(parents=True, exist_ok=True)
    for acc in UNIPROT:
        dest = udir / f"{acc}.fasta"
        if not dest.exists():
            fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", dest)
        print("have", dest.name)

    # bioRxiv supplement.
    bdir = RAW / "biorxiv"
    bdir.mkdir(parents=True, exist_ok=True)
    missing = []
    for name, url in BIORXIV.items():
        dest = bdir / name
        if dest.exists() and dest.read_bytes()[:2] == b"PK":
            print("have", name)
            continue
        try:
            fetch(url, dest)
            if dest.read_bytes()[:2] != b"PK":
                raise ValueError("not a zip (bioRxiv likely served a bot check page)")
            print("downloaded", name)
        except Exception as e:  # noqa: BLE001
            dest.unlink(missing_ok=True)
            missing.append((name, url, e))
    if missing:
        print("\nbioRxiv refused the scripted download. Download these in a browser and save them to", bdir)
        for name, url, e in missing:
            print(f"  {name}: {url}\n    ({e})")
        print("Supplementary files list: https://www.biorxiv.org/content/10.64898/2026.11.24.768933v1.supplementary-material")


if __name__ == "__main__":
    main()
