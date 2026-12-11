"""Expression of every rhodopsin-annotated gene, and of genes the preprint discusses.

Outputs: results/tables/rhodopsin_expression.csv (TPM per library and treatment means),
results/tables/key_gene_means.csv (treatment means for PPRs, VDE, ZEP3, PPA, psbA, RDH5),
results/tables/rhodopsin_fold_changes.csv (the ratios quoted in the preprint, recomputed).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import GENES, PSUB, SHYP, TABLES, flat, load_tpm


def means(df, groups, gene):
    r = df.loc[df.gene == gene]
    return {t: float(r[libs].values.mean()) for t, libs in groups.items()}


def main():
    E, F = load_tpm("psub"), load_tpm("shyp")
    out = []
    for sp, df, groups in (("P. subcurvata", E, PSUB), ("S. hyperborea", F, SHYP)):
        m = df["PFAMs"].astype(str).str.contains("Bac_rhodopsin") | df["Description"].astype(str).str.contains("rhodopsin", case=False)
        sub = df.loc[m, ["gene", "Description", "classification"] + flat(groups)].copy()
        for t, libs in groups.items():
            sub[f"mean {t}"] = sub[libs].mean(axis=1)
        sub.insert(0, "species", sp)
        out.append(sub)
    pd.concat(out).round(2).to_csv(TABLES / "rhodopsin_expression.csv", index=False)

    key = []
    for name, gene in GENES.items():
        df, groups = (F, SHYP) if name.startswith("Sh_") else (E, PSUB)
        key.append(dict(name=name, gene=gene, **{k: round(v, 1) for k, v in means(df, groups, gene).items()}))
    key = pd.DataFrame(key)
    key.to_csv(TABLES / "key_gene_means.csv", index=False)
    print(key.to_string(index=False))

    g = key.set_index("name")
    fc = [
        ("Ps_PPR1, green: low Fe / high Fe", g.loc["Ps_PPR1", "Green, low Fe"] / g.loc["Ps_PPR1", "Green, high Fe"], "about 3x (text)"),
        ("Ps_PPR2, blue/red: low Fe / high Fe", g.loc["Ps_PPR2", "B/R, low Fe"] / g.loc["Ps_PPR2", "B/R, high Fe"], "about 7x (text)"),
        ("Sh_PPR, low Fe: blue/red / green", g.loc["Sh_PPR", "B/R, low Fe"] / g.loc["Sh_PPR", "Green, low Fe"], "about 50% higher (text)"),
        ("Sh_PPR, high Fe: blue/red / green", g.loc["Sh_PPR", "B/R, high Fe"] / g.loc["Sh_PPR", "Green, high Fe"], "not stated"),
    ]
    for t in SHYP:
        fc.append((f"second S. hyperborea rhodopsin / Sh_PPR, {t}", g.loc["Sh_second_rhodopsin", t] / g.loc["Sh_PPR", t], "not in the preprint"))
    a = np.log1p(F.loc[F.gene == GENES["Sh_PPR"], flat(SHYP)].values[0])
    b = np.log1p(F.loc[F.gene == GENES["Sh_second_rhodopsin"], flat(SHYP)].values[0])
    fc.append(("Pearson r, log1p TPM, Sh_PPR vs second rhodopsin (12 libraries)", float(np.corrcoef(a, b)[0, 1]), "not in the preprint"))
    fc = pd.DataFrame(fc, columns=["comparison", "value", "preprint"])
    fc["value"] = fc["value"].round(2)
    fc.to_csv(TABLES / "rhodopsin_fold_changes.csv", index=False)
    print(fc.to_string(index=False))


if __name__ == "__main__":
    main()
