"""BLAST key sequences against NCBI nt (megablast, NCBI's public BLAST URL API).

Queries
- the two 18S consensus sequences from 07_sra_18s_check.py (one blue/red, one green library),
- the main blue/red plastid contig (k123_147945, carries the blue/red psbA),
- the contigs carrying Ps_PPR2 (k123_140558) and Ps_PPR1 (k123_128084).
Follows NCBI's usage guidance: one submission per 10 s, status polls no more than once a minute.
Output: results/tables/blast_top_hits.csv
"""
import sys
from pathlib import Path
import re
import time
import urllib.parse
import urllib.request

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import RAW, SEQS, TABLES, read_fasta

BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EMAIL = "replace-with-your-email@example.org"  # NCBI asks for a contact address
CONTIGS = {"plastid contig, blue/red (k123_147945)": "k123_147945",
           "Ps_PPR2 contig (k123_140558)": "k123_140558",
           "Ps_PPR1 contig (k123_128084)": "k123_128084"}


def put(seq):
    q = {"CMD": "Put", "PROGRAM": "blastn", "MEGABLAST": "on", "DATABASE": "nt", "QUERY": seq,
         "HITLIST_SIZE": "15", "EMAIL": EMAIL, "TOOL": "Psubcurvata-rhodopsin-preprint-review"}
    r = urllib.request.urlopen(BLAST, data=urllib.parse.urlencode(q).encode(), timeout=120).read().decode()
    return re.search(r"RID = (\S+)", r).group(1)


def ready(rid):
    st = urllib.request.urlopen(f"{BLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}", timeout=60).read().decode()
    if "Status=FAILED" in st or "Status=UNKNOWN" in st:
        raise RuntimeError(f"BLAST {rid} failed")
    return "Status=READY" in st


def hits(rid):
    t = urllib.request.urlopen(f"{BLAST}?CMD=Get&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Tabular&DESCRIPTIONS=15&ALIGNMENTS=15&RID={rid}",
                               timeout=120).read().decode()
    return [l.split("\t") for l in t.splitlines() if l and not l.startswith("#") and l.count("\t") > 8]


def titles(accs):
    q = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(accs), "retmode": "json"})
    import json
    d = json.load(urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + q, timeout=60))["result"]
    return {d[u]["accessionversion"]: d[u]["title"] for u in d["uids"]}


def main():
    queries = dict(read_fasta(SEQS / "ssu_consensus.fasta"))
    ctg = read_fasta(RAW / "zenodo" / "psub_final.contigs.fa", set(CONTIGS.values()))
    queries.update({name: ctg[c] for name, c in CONTIGS.items()})
    rids = {}
    for name, seq in queries.items():
        rids[name] = put(seq)
        print("submitted", name, rids[name])
        time.sleep(11)
    done = {}
    while len(done) < len(rids):
        time.sleep(60)
        for name, rid in rids.items():
            if name not in done and ready(rid):
                done[name] = hits(rid)
                print("done", name)
    rows = []
    for name, hs in done.items():
        seen = []
        for f in hs:
            if f[1] in seen:
                continue
            seen.append(f[1])
            rows.append(dict(query=name, subject=f[1], identity_pct=float(f[2]), aligned_length=int(f[3]), evalue=f[10]))
            if len(seen) == 8:
                break
    df = pd.DataFrame(rows)
    t = titles(sorted(df.subject.unique()))
    df["title"] = df.subject.map(t)
    df.to_csv(TABLES / "blast_top_hits.csv", index=False)
    for q, g in df.groupby("query", sort=False):
        print("==", q)
        print(g[["identity_pct", "aligned_length", "title"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
