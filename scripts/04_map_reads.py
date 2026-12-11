"""Count reads per contig: map each library's reads to its species' Zenodo coassembly.

minimap2 (-x sr, primary alignments only) maps the reads from 01_fetch_reads.py to the
coassembly of the species named in SRA. A read counts toward a contig when its primary
alignment covers >= 60 bp at >= 95% identity. Counts are later scaled to reads per million
streamed reads (RPM), so they compare between libraries; RPM is not length-normalized.
Requires minimap2 on PATH. Index files are about 1-2 GB each and live in data/derived/.

Outputs: data/derived/contig_counts_<species>.csv.gz, results/tables/mapping_summary.csv
"""
import sys
from pathlib import Path
import collections
import subprocess

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import DERIVED, RAW, SPECIES_CODE, TABLES, libraries, reads_path, run

MIN_ALN, MIN_ID = 60, 0.95


def n_reads(fa):
    with open(fa) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def count(idx, reads):
    p = subprocess.Popen(f"minimap2 -x sr --secondary=no -t 2 {idx} {reads} 2>/dev/null", shell=True,
                         stdout=subprocess.PIPE, text=True)
    seen, c = set(), collections.Counter()
    for line in p.stdout:
        f = line.split("\t", 12)
        if f[0] in seen or "tp:A:P" not in line:
            continue
        alen = int(f[10])
        if alen >= MIN_ALN and int(f[9]) / alen >= MIN_ID:
            c[f[5]] += 1
            seen.add(f[0])
    assert p.wait() == 0, "minimap2 failed"
    return c


def main():
    lib = libraries()
    summary = []
    for sp, code in SPECIES_CODE.items():
        idx = DERIVED / f"{code}.mmi"
        if not idx.exists():
            run(f"minimap2 -x sr -t 2 -d {idx} {RAW / 'zenodo' / f'{code}_final.contigs.fa'} 2>/dev/null")
        counts = {}
        for r in lib[lib.species == sp].itertuples():
            c = count(idx, reads_path(r.library))
            total = n_reads(reads_path(r.library))
            counts[r.library] = c
            summary.append(dict(library=r.library, species=sp, treatment=r.treatment, reads=total,
                                mapped=sum(c.values()), pct_mapped=round(100 * sum(c.values()) / total, 1)))
            print(summary[-1])
        df = pd.DataFrame(counts).fillna(0).astype(int)
        df.index.name = "contig"
        df.to_csv(DERIVED / f"contig_counts_{code}.csv.gz")
    pd.DataFrame(summary).to_csv(TABLES / "mapping_summary.csv", index=False)


if __name__ == "__main__":
    main()
