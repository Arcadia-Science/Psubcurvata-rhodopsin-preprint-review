"""Parse the preprint's supplemental tables into tidy files.

Inputs: data/raw/biorxiv/media-2.zip (Supplemental Tables workbook).
Outputs:
- data/derived/tpm_psub.pkl, tpm_shyp.pkl: per-gene TPM for each library with annotations and
  a joined EUKulele lineage string (Supplemental Tables 1E and 1F).
- data/derived/lib2srr.json: library name to SRA run accession (Supplemental Table 1V).
- results/tables/reported_anova.csv, reported_tukey.csv: the physiology statistics the authors
  report (Supplemental Tables 1A, 1B and 1C), unchanged, in long form.
"""
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, TABLES, save_json, supplement_workbook


def read_sheet(xp, name):
    try:
        return pd.read_excel(xp, sheet_name=name, header=None, engine="calamine")
    except Exception:  # noqa: BLE001  (python-calamine not installed)
        return pd.read_excel(xp, sheet_name=name, header=None)


def tpm_table(raw):
    hdr = [str(c) if pd.notna(c) else "" for c in raw.iloc[2].tolist()]
    df = raw.iloc[3:].reset_index(drop=True)
    i0, i1 = hdr.index("full_classification"), hdr.index("classification")
    lineage = pd.Series(["|".join(str(x) for x in row if pd.notna(x)) for row in df.iloc[:, i0:i1 + 1].values], index=df.index)
    df.columns = [h if h else f"_lineage_{k}" for k, h in enumerate(hdr)]
    df = df.rename(columns={"Gene": "gene", "gene_num": "gene"})
    df["lineage"] = lineage
    libs = [c for c in df.columns if c.startswith("L_")]
    df[libs] = df[libs].astype(float)
    return df.drop(columns=[c for c in df.columns if c.startswith("_lineage_")])


def stats_long(raw, title_rows=2):
    rows, cur = [], None
    for r in raw.iloc[title_rows:].itertuples(index=False):
        r = list(r)
        if isinstance(r[0], str) and r[0].strip():
            cur = r[0].strip()
        if r[1] is None or (isinstance(r[1], float) and pd.isna(r[1])):
            continue
        rows.append([cur, str(r[1]).replace("\xa0", " ").strip()] + r[2:7])
    return rows


def main():
    xp = supplement_workbook()
    print("workbook:", xp.name)
    for sheet, sp in (("Table 1E", "psub"), ("Table 1F", "shyp")):
        df = tpm_table(read_sheet(xp, sheet))
        df.to_pickle(DERIVED / f"tpm_{sp}.pkl")
        print(sp, df.shape, "genes x columns")

    v = read_sheet(xp, "Table 1V")
    v.columns = v.iloc[1].tolist()
    v = v.iloc[2:]
    save_json(dict(zip(v["library_ID"], v["accession"])), DERIVED / "lib2srr.json")
    print("SRA runs:", len(v), "| BioProject in table:", sorted(set(v["bioproject_accession"])))

    a = pd.DataFrame(stats_long(read_sheet(xp, "Table 1A")),
                     columns=["data", "source", "pct_variation", "p", "summary", "significant", "_"]).drop(columns="_")
    a["source"] = a["source"].replace({"Row Factor": "iron", "Column Factor": "light", "Row Factor x Column Factor": "iron x light"})
    a.to_csv(TABLES / "reported_anova.csv", index=False)
    tk = []
    for sheet in ("Table 1B", "Table 1C"):
        tk += [r[:3] + [r[6]] for r in stats_long(read_sheet(xp, sheet))]
    pd.DataFrame(tk, columns=["data", "comparison", "mean_diff", "adj_p"]).to_csv(TABLES / "reported_tukey.csv", index=False)
    print("wrote reported_anova.csv and reported_tukey.csv")


if __name__ == "__main__":
    main()
