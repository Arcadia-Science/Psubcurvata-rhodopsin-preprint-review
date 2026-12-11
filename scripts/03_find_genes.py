"""Find rhodopsin and psbA ORFs in the authors' Zenodo ORF predictions.

Searches each species' ORF proteins (Zenodo record 20869403) against three UniProt references
with DIAMOND blastp (--more-sensitive, e-value <= 1e-10):
- Q2S2F8, Salinibacter ruber xanthorhodopsin, and Q9F7P4, green proteorhodopsin EBAC31A08
  (microbial rhodopsins);
- A0T0G9, Phaeodactylum tricornutum PsbA (photosystem II D1, a plastid gene).
Requires DIAMOND on PATH (see envs/environment.yml).

Outputs: results/tables/gene_candidates.csv, data/derived/rhodopsin_orfs.faa
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, RAW, SPECIES_CODE, TABLES, contig_of, read_fasta, run

REF_GROUP = {"Q2S2F8": "rhodopsin", "Q9F7P4": "rhodopsin", "A0T0G9": "psbA"}
COLS = "qseqid sseqid pident length qlen slen evalue bitscore"


def main():
    refs = DERIVED / "references.faa"
    with open(refs, "w") as fh:
        for acc in REF_GROUP:
            seq = "".join((RAW / "uniprot" / f"{acc}.fasta").read_text().split("\n")[1:])
            fh.write(f">{acc}\n{seq}\n")
    run(f"diamond makedb --quiet --in {refs} -d {DERIVED / 'references'}")
    frames = []
    for sp, code in SPECIES_CODE.items():
        out = DERIVED / f"diamond_{code}.tsv"
        run(f"diamond blastp --quiet --more-sensitive -e 1e-10 -k 1 -p 2 -d {DERIVED / 'references'} "
            f"-q {RAW / 'zenodo' / f'{code}_orfs_mgm_11.faa'} -o {out} -f 6 {COLS}")
        d = pd.read_csv(out, sep="\t", names=COLS.split())
        d.insert(0, "species", sp)
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    df = df.rename(columns={"qseqid": "orf", "sseqid": "reference", "qlen": "orf_length", "slen": "reference_length"})
    df["gene_type"] = df.reference.map(REF_GROUP)
    df["contig"] = df.orf.map(contig_of)
    df = df.sort_values(["gene_type", "species", "bitscore"], ascending=[True, True, False])
    df.to_csv(TABLES / "gene_candidates.csv", index=False)
    print(df.groupby(["gene_type", "species"]).size())
    print(df[df.gene_type == "rhodopsin"].to_string(index=False))

    with open(DERIVED / "rhodopsin_orfs.faa", "w") as fh:
        for sp, code in SPECIES_CODE.items():
            want = set(df[(df.gene_type == "rhodopsin") & (df.species == sp)].orf)
            for k, v in read_fasta(RAW / "zenodo" / f"{code}_orfs_mgm_11.faa", want).items():
                fh.write(f">{k} {sp}\n{v.rstrip('*')}\n")


if __name__ == "__main__":
    main()
