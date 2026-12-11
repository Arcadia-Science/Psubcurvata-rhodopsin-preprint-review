"""Check which organism dominates each library, using leftover 18S rRNA reads in the raw SRA data.

PolyA selection and the authors' computational rRNA removal happen before assembly, but the
raw reads in SRA still carry some 18S. This script
1. streams the first N spots of selected libraries from NCBI's SRA-lite files (fastq-dump),
2. fetches a fixed panel of 18S references from NCBI (accessions below),
3. maps reads with minimap2 (-x sr), keeps each read's best hit (aligned length >= 100 bp),
   and counts hits at >= 97% identity per reference group,
4. builds 18S consensus sequences for one blue/red and one green library (samtools consensus),
   which 08_blast_checks.py then BLASTs against nt.

Requires sra-tools, minimap2 and samtools on PATH (see envs/environment.yml).
Outputs: results/tables/ssu_read_counts.csv, results/sequences/ssu_consensus.fasta,
results/figures/ssu_read_share.png
"""
import sys
from pathlib import Path
import argparse
import collections
import json
import subprocess
import urllib.parse
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, FIGURES, SEQS, TABLES

# Fixed 18S panel (GenBank accessions), grouped for reporting.
PANEL = {
    "P. subcurvata": ["OM993293.1", "KX253952.1"],  # OM993293 is the authors' isolate UNC1901
    "Pseudo-nitzschia (other)": ["JF794046.1", "PQ048596.1"],
    "Fragilariopsis": ["OQ229801.1", "OQ229798.1"],
    "Nitzschia clade": ["QB378217.1", "QB313224.1", "PX430635.1", "PX289595.1"],  # Nitzschia, Cylindrotheca
    "Other diatom": ["HQ912616.1", "AY485491.1", "PZ392890.1", "PZ392889.1", "OZ532217.1", "KT861007.1", "KU561162.1", "KU561161.1"],
    "Dinoflagellate": ["OP256581.1", "MN963958.1", "PQ793392.1", "LC385879.1", "PV790206.1", "PZ017598.1", "PP191135.1", "OQ567750.1"],
    "Ciliate": ["PP830534.1", "MH472606.1", "FJ858217.1", "MZ823803.1", "MZ823802.1", "PZ027935.1", "PZ027934.1"],
}
GROUP_OF = {acc: g for g, accs in PANEL.items() for acc in accs}
DEFAULT_LIBS = {"L_1": "B/R, low Fe", "L_3": "B/R, low Fe", "L_2": "B/R, high Fe",
                "L_7": "Green, low Fe", "L_9": "Green, low Fe", "L_8": "Green, high Fe"}
CONSENSUS = {"L_2": "QB378217.1", "L_7": "OM993293.1"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
WORK = DERIVED / "sra"


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def fetch_panel():
    out = WORK / "ssu_panel.fa"
    if out.exists():
        return out
    ids = ",".join(GROUP_OF)
    q = urllib.parse.urlencode({"db": "nuccore", "id": ids, "rettype": "fasta", "retmode": "text"})
    txt = urllib.request.urlopen(EUTILS + "efetch.fcgi?" + q, timeout=120).read().decode()
    recs = []
    for rec in txt.strip().split(">")[1:]:
        head, *seq = rec.split("\n")
        recs.append(f">{head.split()[0]}\n" + "".join(seq))
    out.write_text("\n".join(recs) + "\n")
    return out


def sralite_url(acc):
    q = f"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={acc}&accept-alternate-locations=yes"
    d = json.load(urllib.request.urlopen(q, timeout=60))
    for f in d["result"][0]["files"]:
        if f["name"].endswith("sralite"):
            for loc in f["locations"]:
                if loc.get("service") == "ncbi":
                    return loc["link"]
    raise SystemExit(f"No NCBI-hosted SRA-lite file found for {acc}")


def stream_reads(lib, acc, n):
    out = WORK / f"{lib}_{n}.fa"
    if not out.exists():
        run(f'fastq-dump -X {n} --fasta 0 --stdout "{sralite_url(acc)}" > {out}')
    return out


def best_hits(panel, reads):
    p = subprocess.run(f"minimap2 -x sr --secondary=no -t 2 {panel} {reads}", shell=True, capture_output=True, text=True, check=True)
    best = {}
    for line in p.stdout.splitlines():
        f = line.split("\t")
        alen = int(f[10])
        if alen < 100:
            continue
        idn = int(f[9]) / alen
        if f[0] not in best or idn > best[f[0]][1]:
            best[f[0]] = (f[5], idn)
    return best


def consensus(lib, reads, panel_acc, panel):
    ref = WORK / f"ref_{panel_acc}.fa"
    recs = dict(r.split("\n", 1) for r in panel.read_text().strip().split(">")[1:])
    ref.write_text(f">{panel_acc}\n{recs[panel_acc].replace(chr(10), '')}\n")
    bam = WORK / f"{lib}_ssu.bam"
    run(f"minimap2 -ax sr -t 2 {ref} {reads} 2>/dev/null | samtools sort -o {bam} - && samtools index {bam}")
    out = subprocess.run(f"samtools consensus -a --show-ins yes --show-del no -d 3 {bam}", shell=True,
                         capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).replace("N", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spots", type=int, default=400000, help="spots to stream per library")
    ap.add_argument("--libs", nargs="*", default=list(DEFAULT_LIBS))
    args = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    lib2srr = json.loads((DERIVED / "lib2srr.json").read_text())
    panel = fetch_panel()
    rows, reads_of = [], {}
    for lib in args.libs:
        reads = stream_reads(lib, lib2srr[lib], args.spots)
        reads_of[lib] = reads
        best = best_hits(panel, reads)
        c97 = collections.Counter(GROUP_OF[a] for a, idn in best.values() if idn >= 0.97)
        row = {"library": lib, "run": lib2srr[lib], "treatment": DEFAULT_LIBS.get(lib, ""), "spots": args.spots,
               "ssu_like_reads": len(best)}
        row.update({g: c97.get(g, 0) for g in PANEL})
        row["any_identity_dinoflagellate"] = sum(1 for a, _ in best.values() if GROUP_OF[a] == "Dinoflagellate")
        row["any_identity_ciliate"] = sum(1 for a, _ in best.values() if GROUP_OF[a] == "Ciliate")
        rows.append(row)
        print(row)
    df = pd.DataFrame(rows)
    for g in PANEL:
        df[f"% {g}"] = (100 * df[g] / df["ssu_like_reads"]).round(1)
    df.to_csv(TABLES / "ssu_read_counts.csv", index=False)

    cons = {lib: consensus(lib, reads_of[lib], acc, panel) for lib, acc in CONSENSUS.items() if lib in reads_of}
    with open(SEQS / "ssu_consensus.fasta", "w") as fh:
        for lib, seq in cons.items():
            fh.write(f">{lib}_{DEFAULT_LIBS[lib].replace(' ', '').replace(',', '_')}_18S_consensus length={len(seq)}\n{seq}\n")
    print({k: len(v) for k, v in cons.items()})

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    colors = {"P. subcurvata": "#1b7837", "Pseudo-nitzschia (other)": "#5aae61", "Fragilariopsis": "#99d8c9",
              "Nitzschia clade": "#e08214", "Other diatom": "#a6d96a", "Dinoflagellate": "#b2182b", "Ciliate": "#f4a582"}
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    bottom = [0.0] * len(df)
    labels = [f"{r.library}\n{r.treatment.replace(', ', chr(10))}" for r in df.itertuples()]
    for g, c in colors.items():
        v = df[f"% {g}"].tolist()
        ax.bar(range(len(df)), v, bottom=bottom, color=c, label=g, width=0.8)
        bottom = [b + x for b, x in zip(bottom, v)]
    ax.set_xticks(range(len(df)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("18S-like reads at ≥97% identity (%)")
    ax.set_ylim(0, 100)
    ax.set_title("P. subcurvata libraries: 18S reads in raw SRA data", loc="left", fontsize=9)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    out = FIGURES / "ssu_read_share.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
