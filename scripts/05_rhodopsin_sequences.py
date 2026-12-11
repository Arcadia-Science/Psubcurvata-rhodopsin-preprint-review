"""Compare the rhodopsin protein sequences and map key residues.

Sequences come from the authors' ORF predictions on Zenodo (record 20869403, CC BY 4.0).
Residue positions are mapped by global pairwise alignment (BLOSUM62, gap open 10, extend 1) to
- green proteorhodopsin EBAC31A08 (UniProt Q9F7P4): proton-pump motif D97, T101, E108;
  spectral tuning position 105 (L green, Q blue); retinal lysine K231;
- Salinibacter ruber xanthorhodopsin (UniProt Q2S2F8): G156, the small residue that leaves
  room for a carotenoid antenna.

Outputs: results/sequences/rhodopsins.faa, results/tables/rhodopsin_pairwise_identity.csv,
results/tables/rhodopsin_key_residues.csv
"""
import sys
from pathlib import Path
import itertools

import pandas as pd
import parasail

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import GENES, RAW, SEQS, TABLES, read_fasta

PR_POS = {"D97 (proton acceptor)": 97, "T101": 101, "L105 (color tuning)": 105, "E108 (proton donor)": 108, "K231 (retinal lysine)": 231}
XR_POS = {"G156 (antenna slot)": 156}


def align(a, b):
    r = parasail.nw_trace_scan_16(a, b, 10, 1, parasail.blosum62)
    return r.traceback.query, r.traceback.ref


def identity(a, b):
    qa, qb = align(a, b)
    pairs = [(x, y) for x, y in zip(qa, qb) if x != "-" and y != "-"]
    subs = sum(x != y for x, y in pairs)
    return len(pairs), subs, 100 * (1 - subs / len(pairs))


def residue_at(query, ref, refpos):
    ra, qa = align(ref, query)
    i = 0
    for x, y in zip(ra, qa):
        if x != "-":
            i += 1
            if i == refpos:
                return y
    return None


def main():
    z = RAW / "zenodo"
    psub = read_fasta(z / "psub_orfs_mgm_11.faa", {GENES["Ps_PPR1"], GENES["Ps_PPR2"]})
    shyp = read_fasta(z / "shyp_orfs_mgm_11.faa", {GENES["Sh_PPR"], GENES["Sh_second_rhodopsin"]})
    ref = {acc: "".join(open(RAW / "uniprot" / f"{acc}.fasta").read().split("\n")[1:]) for acc in ("Q2S2F8", "Q9F7P4")}
    S = {"Ps_PPR1": psub[GENES["Ps_PPR1"]], "Ps_PPR2": psub[GENES["Ps_PPR2"]], "Sh_PPR": shyp[GENES["Sh_PPR"]],
         "Sh_second_rhodopsin": shyp[GENES["Sh_second_rhodopsin"]], "S. ruber XR (Q2S2F8)": ref["Q2S2F8"],
         "green PR EBAC31A08 (Q9F7P4)": ref["Q9F7P4"]}
    S = {k: v.rstrip("*") for k, v in S.items()}
    with open(SEQS / "rhodopsins.faa", "w") as fh:
        for k, v in S.items():
            gid = GENES.get(k, k)
            fh.write(f">{k.replace(' ', '_')} {gid}\n{v}\n")

    rows = [dict(a=a, b=b, aligned=n, substitutions=s, identity_pct=round(p, 1))
            for (a, b) in itertools.combinations(S, 2) for n, s, p in [identity(S[a], S[b])]]
    pd.DataFrame(rows).to_csv(TABLES / "rhodopsin_pairwise_identity.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))

    res = []
    for k, q in S.items():
        d = {"protein": k, "length": len(q)}
        d.update({lab: residue_at(q, S["green PR EBAC31A08 (Q9F7P4)"], p) for lab, p in PR_POS.items()})
        d.update({lab: residue_at(q, S["S. ruber XR (Q2S2F8)"], p) for lab, p in XR_POS.items()})
        res.append(d)
    res = pd.DataFrame(res)
    res.to_csv(TABLES / "rhodopsin_key_residues.csv", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
