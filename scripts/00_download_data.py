"""Download the open inputs and build the library table.

Sources
- NCBI SRA, BioProject PRJNA1476717: run accessions and experiment titles. The titles name the
  species, light color and iron condition of each library, for example
  "Pseudo-nitzschia subcurvata - blue light - DFB". DFB (desferrioxamine B) marks the
  iron-limited cultures.
- Zenodo record 20869403 (CC BY 4.0): the authors' per-species coassemblies and ORF proteins.
- UniProt (CC BY 4.0): Salinibacter ruber xanthorhodopsin (Q2S2F8), green proteorhodopsin
  EBAC31A08 (Q9F7P4) and Phaeodactylum tricornutum photosystem II D1 protein, PsbA (A0T0G9).
Raw reads are streamed by 01_fetch_reads.py; NCBI 18S references and BLAST are used later.

Output: results/tables/libraries.csv
"""
import sys
from pathlib import Path
import hashlib
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import BIOPROJECT, RAW, TABLES, UA, ZENODO_RECORD

UNIPROT = ["Q2S2F8", "Q9F7P4", "A0T0G9"]
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url, data=None):
    time.sleep(0.4)  # stay under NCBI's 3 requests per second
    return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=120).read()


def fetch(url, dest):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r, open(dest, "wb") as out:
        while chunk := r.read(1 << 20):
            out.write(chunk)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def library_table():
    ids = json.loads(get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "sra", "term": BIOPROJECT, "retmax": 500, "retmode": "json"})))["esearchresult"]["idlist"]
    xml = get(EUTILS + "efetch.fcgi", urllib.parse.urlencode({"db": "sra", "id": ",".join(ids), "retmode": "xml"}).encode())
    rows = []
    for pkg in ET.fromstring(xml).findall("EXPERIMENT_PACKAGE"):
        exp, run = pkg.find("EXPERIMENT"), pkg.find("RUN_SET/RUN")
        title = exp.findtext("TITLE")
        organism, light, iron = [s.strip() for s in title.split(" - ")]
        rows.append(dict(
            library=exp.findtext("DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME"),
            run=run.get("accession"),
            spots=int(run.get("total_spots")),
            sra_title=title,
            species={"Pseudo-nitzschia subcurvata": "P. subcurvata", "Synedra hyperborea": "S. hyperborea"}[organism],
            light={"blue light": "Blue", "green light": "Green"}[light],
            iron={"DFB": "low Fe", "Fe": "high Fe"}[iron],
        ))
    df = pd.DataFrame(rows)
    df["treatment"] = df.light + ", " + df.iron
    df = df.sort_values("library", key=lambda s: s.str[2:].astype(int)).reset_index(drop=True)
    df.to_csv(TABLES / "libraries.csv", index=False)
    print(df.to_string(index=False))


def main():
    library_table()

    zdir = RAW / "zenodo"
    zdir.mkdir(parents=True, exist_ok=True)
    rec = json.loads(get(f"https://zenodo.org/api/records/{ZENODO_RECORD}"))
    print("Zenodo license:", rec["metadata"]["license"]["id"])
    for f in rec["files"]:
        dest = zdir / f["key"]
        want = f["checksum"].split(":")[1]
        if dest.exists() and md5(dest) == want:
            print("have", dest.name)
            continue
        print("downloading", f["key"], f["size"] // 1_000_000, "MB")
        fetch(f["links"]["self"], dest)
        assert md5(dest) == want, f"md5 mismatch for {dest}"

    udir = RAW / "uniprot"
    udir.mkdir(parents=True, exist_ok=True)
    for acc in UNIPROT:
        dest = udir / f"{acc}.fasta"
        if not dest.exists():
            fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", dest)
        print("have", dest.name)


if __name__ == "__main__":
    main()
