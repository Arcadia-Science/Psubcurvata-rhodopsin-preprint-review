"""Which organism dominates each library? Count leftover 18S rRNA reads in the raw SRA data.

PolyA selection removes most rRNA before sequencing, but raw reads still carry some 18S. This
script maps each library's reads (from 01_fetch_reads.py) to a fixed panel of GenBank 18S
references with minimap2 (-x sr, up to 100 alignments per read) and assigns each read with an
alignment of >= 100 bp to the reference group of its best hit. A read whose best identity is
below 97% is counted as "below 97%", and a read whose best hits in two groups are within 0.5
percentage points of each other is counted as "ambiguous": 18S is conserved, so short reads from
conserved regions can't tell close diatom genera apart. It also builds 18S consensus sequences for
one blue and one green P. subcurvata library (samtools consensus), which 06_blast_checks.py
BLASTs against nt.

Residual 18S reads give a relative signal, not cell counts.
Outputs: results/tables/ssu_read_counts.csv, results/sequences/ssu_consensus.fasta,
results/figures/ssu_read_share.png
"""
import sys
from pathlib import Path
import collections
import subprocess
import time
import urllib.parse
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, FIGURES, SEQS, TABLES, TREATMENTS, UA, libraries, reads_path, run

# Fixed 18S panel (GenBank accessions), grouped for reporting.
PANEL = {
    "P. subcurvata": ["OM993293.1", "KX253952.1"],
    "Pseudo-nitzschia (other)": ["JF794046.1", "PQ048596.1"],
    "Fragilariopsis": ["OQ229801.1", "OQ229798.1"],
    "Nitzschia clade": ["QB378217.1", "QB313224.1", "PX430635.1", "PX289595.1"],  # Nitzschia, Cylindrotheca
    "S. hyperborea": ["ON798419.1", "HQ912621.1", "AY485464.1"],
    "Other diatom": ["HQ912616.1", "AY485491.1", "PZ392890.1", "PZ392889.1", "OZ532217.1", "KT861007.1", "KU561162.1", "KU561161.1"],
    "Dinoflagellate": ["OP256581.1", "MN963958.1", "PQ793392.1", "LC385879.1", "PV790206.1", "PZ017598.1", "PP191135.1", "OQ567750.1"],
    "Ciliate": ["PP830534.1", "MH472606.1", "FJ858217.1", "MZ823803.1", "MZ823802.1", "PZ027935.1", "PZ027934.1"],
}
GROUP_OF = {acc: g for g, accs in PANEL.items() for acc in accs}
CONSENSUS = {"L_2": "QB378217.1", "L_7": "OM993293.1"}  # one blue and one green P. subcurvata library
COLORS = {"P. subcurvata": "#1b7837", "Pseudo-nitzschia (other)": "#5aae61", "Fragilariopsis": "#99d8c9",
          "Nitzschia clade": "#e08214", "S. hyperborea": "#2166ac", "Other diatom": "#a6d96a",
          "Dinoflagellate": "#b2182b", "Ciliate": "#f4a582", "ambiguous": "#969696", "below 97%": "#d9d9d9"}
CATEGORIES = list(COLORS)
WORK = DERIVED / "ssu"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def fetch_panel():
    out = WORK / "ssu_panel.fa"
    if out.exists():
        return out
    q = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(GROUP_OF), "rettype": "fasta", "retmode": "text"})
    txt = urllib.request.urlopen(urllib.request.Request(EUTILS + "efetch.fcgi?" + q, headers=UA), timeout=120).read().decode()
    recs = []
    for rec in txt.strip().split(">")[1:]:
        head, *seq = rec.split("\n")
        recs.append(f">{head.split()[0]}\n" + "".join(seq))
    assert len(recs) == len(GROUP_OF), "some 18S references were not returned"
    out.write_text("\n".join(recs) + "\n")
    time.sleep(0.4)
    return out


def assign(panel, reads):
    """Return {read: group}, with group "below 97%" or "ambiguous" where no single group wins."""
    p = subprocess.run(f"minimap2 -x sr -N 100 -p 0.8 -t 2 {panel} {reads}", shell=True,
                       capture_output=True, text=True, check=True)
    per_read = collections.defaultdict(dict)
    for line in p.stdout.splitlines():
        f = line.split("\t")
        alen = int(f[10])
        if alen < 100:
            continue
        idn, g = int(f[9]) / alen, GROUP_OF[f[5]]
        per_read[f[0]][g] = max(idn, per_read[f[0]].get(g, 0))
    out = {}
    for read, ids in per_read.items():
        top = max(ids.values())
        tied = [g for g, v in ids.items() if v >= top - 0.005]
        out[read] = "below 97%" if top < 0.97 else (tied[0] if len(tied) == 1 else "ambiguous")
    return out


def consensus(lib, reads, acc, panel):
    recs = dict(r.split("\n", 1) for r in panel.read_text().strip().split(">")[1:])
    ref = WORK / f"ref_{acc}.fa"
    ref.write_text(f">{acc}\n{recs[acc].replace(chr(10), '')}\n")
    bam = WORK / f"{lib}_ssu.bam"
    run(f"minimap2 -ax sr -t 2 {ref} {reads} 2>/dev/null | samtools sort -o {bam} - && samtools index {bam}")
    out = subprocess.run(f"samtools consensus -a --show-ins yes --show-del no -d 3 {bam}", shell=True,
                         capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).replace("N", "")


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    panel = fetch_panel()
    lib = libraries()
    rows = []
    for r in lib.itertuples():
        a = assign(panel, reads_path(r.library))
        c = collections.Counter(a.values())
        row = {"library": r.library, "run": r.run, "species": r.species, "treatment": r.treatment,
               "ssu_like_reads": len(a)}
        row.update({g: c.get(g, 0) for g in CATEGORIES})
        rows.append(row)
        print(r.library, r.species, r.treatment, {k: v for k, v in row.items() if k in CATEGORIES and v})
    df = pd.DataFrame(rows)
    for g in CATEGORIES:
        df[f"% {g}"] = (100 * df[g] / df["ssu_like_reads"]).round(1)
    df.to_csv(TABLES / "ssu_read_counts.csv", index=False)

    with open(SEQS / "ssu_consensus.fasta", "w") as fh:
        for l, acc in CONSENSUS.items():
            t = lib.set_index("library").loc[l, "treatment"].replace(", ", "_").replace(" ", "")
            seq = consensus(l, reads_path(l), acc, panel)
            fh.write(f">{l}_Psub_{t}_18S_consensus length={len(seq)}\n{seq}\n")
            print("consensus", l, len(seq))

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True, gridspec_kw={"wspace": 0.08})
    for ax, sp in zip(axes, ["P. subcurvata", "S. hyperborea"]):
        d = df[df.species == sp].copy()
        d["order"] = d.treatment.map(TREATMENTS.index)
        d["num"] = d.library.str[2:].astype(int)
        d = d.sort_values(["order", "num"])
        bottom = [0.0] * len(d)
        for g, c in COLORS.items():
            v = d[f"% {g}"].tolist()
            ax.bar(range(len(d)), v, bottom=bottom, color=c, label=g, width=0.8)
            bottom = [b + x for b, x in zip(bottom, v)]
        ax.set_xticks(range(len(d)))
        ax.set_xticklabels(d.library.str.replace("L_", ""), fontsize=7)
        for i, t in enumerate(TREATMENTS):
            ax.text(3 * i + 1, -14, t.replace(", ", "\n"), ha="center", va="top", fontsize=7)
        ax.set_title(f"Libraries labelled ${sp.split()[0]}$ ${sp.split()[1]}$ in SRA", loc="left", fontsize=8)
        ax.set_ylim(0, 100)
    axes[0].set_ylabel("18S-like reads (%)")
    axes[0].text(-0.9, -6, "Library", ha="right", va="top", fontsize=7)
    axes[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    out = FIGURES / "ssu_read_share.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
