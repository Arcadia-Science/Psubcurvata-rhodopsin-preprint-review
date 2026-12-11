"""Expression of the rhodopsin and psbA contigs, and contigs that switch with light.

Uses the read counts from 04_map_reads.py, scaled to reads per million streamed reads (RPM).
1. For every candidate ORF from 03_find_genes.py, reports the RPM of its contig in each library
   and the mean per treatment. An ORF counts as expressed when one treatment mean is >= 5 RPM.
2. Counts "switch" contigs: mean >= 10 RPM in one light (or iron) condition and < 1 RPM in every
   library of the other condition. The iron split is the comparison for the light split.
3. Picks the P. subcurvata contigs that 07_blast_checks.py BLASTs: the expressed rhodopsins of
   at least 200 aa, and two full-length (>= 300 aa) psbA ORFs: the one with the highest mean in
   blue libraries, and the highest-expressed one of those higher in green than in blue.
The figure shows the expressed rhodopsins (>= 200 aa) and full-length psbA ORFs.

Outputs: results/tables/gene_rpm.csv, results/tables/switch_contig_counts.csv,
results/figures/rhodopsin_psbA_expression.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, FIGURES, SPECIES_CODE, TABLES, TREATMENTS, libraries

EXPRESSED, ON, OFF = 5, 10, 1
ABBR = {"P. subcurvata": "Psub", "S. hyperborea": "Shyp"}
TCOL = {"Blue, low Fe": "#2166ac", "Blue, high Fe": "#67a9cf", "Green, low Fe": "#1b7837", "Green, high Fe": "#7fbf7b"}


def rpm_table(sp):
    counts = pd.read_csv(DERIVED / f"contig_counts_{SPECIES_CODE[sp]}.csv.gz", index_col=0)
    reads = pd.read_csv(TABLES / "mapping_summary.csv").set_index("library")["reads"]
    return counts / reads[counts.columns] * 1e6


def main():
    lib = libraries()
    cand = pd.read_csv(TABLES / "gene_candidates.csv")
    rows, switch = [], []
    for sp in SPECIES_CODE:
        L = lib[lib.species == sp]
        groups = {t: L[L.treatment == t].library.tolist() for t in TREATMENTS}
        R = rpm_table(sp)
        c = cand[cand.species == sp].copy()
        sub = R.reindex(c.contig).fillna(0)
        for t, libs in groups.items():
            c[f"mean RPM {t}"] = sub[libs].mean(axis=1).round(1).values
        for l in L.library:
            c[l] = sub[l].round(1).values
        c["max_treatment_mean"] = c[[f"mean RPM {t}" for t in TREATMENTS]].max(axis=1)
        c["expressed"] = c.max_treatment_mean >= EXPRESSED
        c["label"] = ABBR[sp] + " " + c.gene_type + " " + c.orf
        rows.append(c)

        splits = {"light": (L[L.light == "Blue"].library, L[L.light == "Green"].library),
                  "iron": (L[L.iron == "low Fe"].library, L[L.iron == "high Fe"].library)}
        names = {"light": ("blue", "green"), "iron": ("low Fe", "high Fe")}
        for factor, (a, b) in splits.items():
            for (x, y), (nx, ny) in [((a, b), names[factor]), ((b, a), names[factor][::-1])]:
                n = int(((R[x].mean(axis=1) >= ON) & (R[y].max(axis=1) < OFF)).sum())
                switch.append(dict(species=sp, factor=factor, on_in=nx, off_in=ny, contigs=n))
    g = pd.concat(rows, ignore_index=True)

    ps = g[(g.species == "P. subcurvata")]
    pick = set(ps[(ps.gene_type == "rhodopsin") & ps.expressed & (ps.orf_length >= 200)].orf)
    psb = ps[(ps.gene_type == "psbA") & (ps.orf_length >= 300)]  # full-length psbA (about 360 aa)
    blue = psb[["mean RPM Blue, low Fe", "mean RPM Blue, high Fe"]].mean(axis=1)
    green = psb[["mean RPM Green, low Fe", "mean RPM Green, high Fe"]].mean(axis=1)
    pick.add(psb.loc[blue.idxmax(), "orf"])
    pick.add(psb.loc[green[green > blue].idxmax(), "orf"])  # top psbA that is higher in green than blue
    g["blast_query"] = g.orf.isin(pick)
    g.to_csv(TABLES / "gene_rpm.csv", index=False)
    show = ["species", "gene_type", "orf", "orf_length"] + [f"mean RPM {t}" for t in TREATMENTS]
    print(g[g.expressed][show].to_string(index=False))
    sw = pd.DataFrame(switch)
    sw.to_csv(TABLES / "switch_contig_counts.csv", index=False)
    print(sw.to_string(index=False))

    # Figure: expressed rhodopsins (>= 200 aa) of each species, and the two picked psbA contigs.
    panels = [("P. subcurvata", "rhodopsin"), ("P. subcurvata", "psbA"), ("S. hyperborea", "rhodopsin")]
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True, gridspec_kw={"wspace": 0.35})
    for ax, (sp, gt), letter in zip(axes, panels, "abc"):
        d = g[(g.species == sp) & (g.gene_type == gt)]
        d = d[d.expressed & (d.orf_length >= (300 if gt == "psbA" else 200))]
        d = d.sort_values("max_treatment_mean", ascending=False)
        L = lib[lib.species == sp]
        for i, r in enumerate(d.itertuples()):
            for j, t in enumerate(TREATMENTS):
                libs = L[L.treatment == t].library
                raw = d.loc[r.Index, list(libs)].astype(float).values
                x = i + (j - 1.5) * 0.18
                ax.scatter([x] * len(raw), np.maximum(raw, 0.1), s=10, color=TCOL[t], edgecolor="none",
                           label=t if i == 0 else None, zorder=3)
                ax.plot([x - 0.07, x + 0.07], [max(raw.mean(), 0.1)] * 2, color="k", lw=1, zorder=4)
        ax.set_yscale("log")
        ax.set_xticks(range(len(d)))
        ax.set_xticklabels([o.replace("k123_", "") for o in d.orf], rotation=45, ha="right", fontsize=7)
        ax.set_title(f"$\\it{{{sp.split()[0]}\\ {sp.split()[1]}}}$ coassembly\n{gt}", loc="left", fontsize=8)
        ax.text(-0.22, 1.13, letter, transform=ax.transAxes, fontweight="bold", fontsize=9)
    axes[0].set_ylabel("Reads per million (log)")
    axes[1].set_xlabel("ORF (k123_ prefix dropped); 0.1 marks zero reads")
    axes[2].legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    out = FIGURES / "rhodopsin_psbA_expression.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
