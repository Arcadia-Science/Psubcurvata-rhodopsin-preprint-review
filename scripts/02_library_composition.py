"""What organisms each library's transcripts come from, by the preprint's own gene taxonomy.

Each gene in Supplemental Tables 1E/1F carries a EUKulele lineage. Summing TPM by lineage group
gives the share of each library's expression assigned to Pseudo-nitzschia, other diatoms,
dinoflagellates, ciliates or nothing. Caveat: "dinoflagellate" labels can come from reference
transcriptomes of dinoflagellates that carry a diatom endosymbiont (for example Kryptoperidinium),
so 07_sra_18s_check.py checks organism identity independently with 18S reads.

Outputs: results/tables/taxon_share_psub.csv, taxon_share_shyp.csv,
results/figures/library_composition_and_switch_genes.png
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import FIGURES, GENES, PSUB, SHYP, TABLES, flat, lineage_group, load_tpm

CATS = ["Pseudo-nitzschia", "Other diatom", "Dinoflagellate (label)", "Ciliate", "Other / unassigned"]
COLORS = {"Pseudo-nitzschia": "#1b7837", "Other diatom": "#a6d96a", "Dinoflagellate (label)": "#b2182b",
          "Ciliate": "#f4a582", "Other / unassigned": "#d9d9d9"}
TCOL = {"B/R, low Fe": "#2166ac", "B/R, high Fe": "#92c5de", "Green, low Fe": "#5aae61", "Green, high Fe": "#d9f0d3"}


def shares(df, groups):
    libs = flat(groups)
    comp = df[libs].groupby(lineage_group(df)).sum()
    return (comp / comp.sum() * 100).reindex(CATS).fillna(0)


def main():
    E, F = load_tpm("psub"), load_tpm("shyp")
    cps, csh = shares(E, PSUB), shares(F, SHYP)
    cps.round(2).to_csv(TABLES / "taxon_share_psub.csv")
    csh.round(2).to_csv(TABLES / "taxon_share_shyp.csv")
    for name, comp, groups in (("P. subcurvata", cps, PSUB), ("S. hyperborea", csh, SHYP)):
        print(name)
        for t, libs in groups.items():
            print(f"  {t:15s} Pseudo-nitzschia {comp.loc['Pseudo-nitzschia', libs].round(1).tolist()}"
                  f"  dinoflagellate label {comp.loc['Dinoflagellate (label)', libs].round(1).tolist()}")

    genes = [("Ps_PPR1", "Ps_PPR1"), ("Ps_PPR2", "Ps_PPR2"), ("Ps_psbA_BR_contig", "psbA (B/R contig)"),
             ("Ps_psbA_green_contig", "psbA (green contig)"), ("Ps_VDE", "VDE"), ("Ps_ZEP3", "ZEP3")]
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.0), gridspec_kw={"width_ratios": [1, 1, 1.35], "wspace": 0.6})
    for ax, comp, groups, title in ((axes[0], cps, PSUB, "P. subcurvata libraries"), (axes[1], csh, SHYP, "S. hyperborea libraries")):
        libs = flat(groups)
        bottom = np.zeros(len(libs))
        for c in CATS:
            v = comp.loc[c, libs].values
            ax.bar(range(len(libs)), v, bottom=bottom, color=COLORS[c], width=0.85, label=c, edgecolor="none")
            bottom += v
        ax.set_xticks([1, 4, 7, 10])
        ax.set_xticklabels(["B/R\nlow", "B/R\nhigh", "G\nlow", "G\nhigh"])
        ax.set_xlabel("Light, iron")
        ax.set_ylim(0, 100)
        ax.set_xlim(-0.6, 11.6)
        for x in (2.5, 5.5, 8.5):
            ax.axvline(x, color="white", lw=1.5)
        ax.set_title(title, fontstyle="italic", loc="left", fontsize=9)
    axes[0].set_ylabel("Share of library TPM (%)")
    axes[1].set_yticklabels([])
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", ncol=2, bbox_to_anchor=(0.08, -0.10), frameon=False, handlelength=1, fontsize=8)
    ax = axes[2]
    rng = np.random.default_rng(0)
    for gi, (key, label) in enumerate(genes):
        row = E.loc[E.gene == GENES[key]]
        for ti, (t, libs) in enumerate(PSUB.items()):
            y = np.clip(row[libs].values.astype(float)[0], 0.1, None)
            x = gi + (ti - 1.5) * 0.18 + rng.uniform(-0.03, 0.03, len(y))
            ax.scatter(x, y, s=12, color=TCOL[t], edgecolor="k", linewidth=0.3, zorder=3, label=t if gi == 0 else None)
    ax.set_yscale("log")
    ax.set_ylim(0.07, 3000)
    ax.set_yticks([0.1, 1, 10, 100, 1000])
    ax.set_yticklabels(["≤0.1", "1", "10", "100", "1k"])
    ax.minorticks_off()
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([g[1] for g in genes], rotation=40, ha="right")
    ax.set_ylabel("Expression (TPM)")
    ax.set_title("Genes switching with light", loc="left", fontsize=9)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.55), ncol=2, frameon=False, handletextpad=0.2, fontsize=8)
    for a, lt in zip(axes, "abc"):
        a.text(-0.18, 1.04, lt, transform=a.transAxes, fontweight="bold", fontsize=10)
    out = FIGURES / "library_composition_and_switch_genes.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
