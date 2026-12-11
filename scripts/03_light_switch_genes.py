"""Genes that are fully on in one condition and off in the other.

A gene "switches" with a factor when its TPM is at least 10 in every library on one side and at
most 1 in every library on the other side (six libraries each side). Regulation dims or boosts
genes; thousands of genes switching completely, including chloroplast-encoded psbA, points to a
different organism on each side.

Outputs: results/tables/switch_gene_counts.csv, switch_genes_psub_light.csv, psbA_contigs_psub.csv
"""
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import PSUB, SHYP, TABLES, light_sets, load_tpm

ON, OFF = 10, 1


def switches(df, a, b):
    on_a = (df[a].min(axis=1) >= ON) & (df[b].max(axis=1) <= OFF)
    on_b = (df[b].min(axis=1) >= ON) & (df[a].max(axis=1) <= OFF)
    return on_a, on_b


def main():
    rows, keep = [], None
    for sp, groups in (("P. subcurvata", PSUB), ("S. hyperborea", SHYP)):
        df = load_tpm("psub" if sp.startswith("P") else "shyp")
        s = light_sets(groups)
        for factor, (a, b, la, lb) in {"light": (s["BR"], s["G"], "blue/red", "green"),
                                        "iron": (s["lowFe"], s["highFe"], "low Fe", "high Fe")}.items():
            on_a, on_b = switches(df, a, b)
            so = df["seed_ortholog"].astype(str)
            paired = (set(so[on_a]) & set(so[on_b])) - {"-", "nan"}
            rows.append(dict(species=sp, factor=factor, genes_mean_tpm_ge10=int((df[a + b].mean(axis=1) >= ON).sum()),
                             on_only_first=int(on_a.sum()), first=la, on_only_second=int(on_b.sum()), second=lb,
                             orthologs_with_a_copy_on_each_side=len(paired)))
            if sp == "P. subcurvata" and factor == "light":
                df["mean_BR"], df["mean_G"] = df[a].mean(axis=1), df[b].mean(axis=1)
                keep = df.loc[on_a | on_b, ["gene", "Preferred_name", "Description", "classification", "mean_BR", "mean_G"]].copy()
                keep["on_under"] = ["blue/red" if x else "green" for x in on_a[on_a | on_b]]
                psba = df.loc[(df["Preferred_name"].astype(str) == "psbA") & ((df["mean_BR"] > 5) | (df["mean_G"] > 5)),
                              ["gene", "classification", "mean_BR", "mean_G"]]
    counts = pd.DataFrame(rows)
    counts.to_csv(TABLES / "switch_gene_counts.csv", index=False)
    keep.round(2).to_csv(TABLES / "switch_genes_psub_light.csv", index=False)
    psba.round(2).sort_values("mean_BR", ascending=False).to_csv(TABLES / "psbA_contigs_psub.csv", index=False)
    print(counts.to_string(index=False))
    print(psba.round(1).sort_values("mean_BR", ascending=False).head(6).to_string(index=False))


if __name__ == "__main__":
    main()
