"""Pull out the reported statistics that the review discusses, next to what the text says.

Inputs: results/tables/reported_anova.csv and reported_tukey.csv (from 01_parse_supplement.py),
which hold the authors' own Prism output from Supplemental Tables 1A to 1C.
Output: results/tables/stats_checks.csv
"""
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import TABLES


def main():
    a = pd.read_csv(TABLES / "reported_anova.csv")
    a["data"] = a["data"].ffill()
    t = pd.read_csv(TABLES / "reported_tukey.csv")
    t["data"] = t["data"].ffill()

    def anova(data, source):
        r = a[(a.data == data) & (a.source == source)].iloc[0]
        return r.p, r.pct_variation

    def tukey(data, comp):
        return t[(t.data == data) & (t.comparison == comp)].iloc[0].adj_p

    rows = []
    p, pct = anova("P. subcurvata growth rates", "iron")
    rows.append(("P. subcurvata growth, iron main effect (Table 1A)", p, f"{pct}% of variance",
                 "text: growth did not vary with iron (p > 0.273)"))
    for src in ("light", "iron"):
        p, pct = anova("P. subcurvata Total Chl a:Carbon ratio", src)
        rows.append((f"P. subcurvata Chl a:C, {src} main effect (Table 1A)", p, f"{pct}% of variance",
                     "text: chlorophyll a reduced under low iron"))
    for pig in ("diadinoxanthin", "diatoxanthin"):
        rows.append((f"P. subcurvata {pig}, low Fe green vs blue/red (Table 1C)", tukey(f"P. subcurvata {pig}", "DFB:Green vs. DFB:Blue"), "",
                     "text: DD and DT highest under blue/red; antenna hypothesis"))
        rows.append((f"P. subcurvata {pig}, high Fe green vs blue/red (Table 1C)", tukey(f"P. subcurvata {pig}", "Fe:Green vs. Fe:Blue"), "", ""))
    rows.append(("S. hyperborea diatoxanthin, high Fe green vs blue/red (Table 1C)",
                 tukey("S. hyperborea diatoxanthin", "Fe:Green vs. Fe:Blue"), "",
                 "text: light had a clear effect on DT under high iron"))
    out = pd.DataFrame(rows, columns=["test", "p", "note", "what the text says"])
    out.to_csv(TABLES / "stats_checks.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
