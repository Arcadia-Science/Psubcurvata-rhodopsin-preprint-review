"""BLAST key sequences against NCBI nt (megablast, NCBI's public BLAST URL API).

Queries
- the two 18S consensus sequences from 02_ssu_composition.py (one blue, one green P. subcurvata
  library),
- two full-length psbA contigs of the P. subcurvata coassembly, the top one in blue libraries
  and the top one of those higher in green than in blue,
- the contigs carrying the expressed P. subcurvata rhodopsins,
all chosen by 05_expression.py (results/tables/gene_rpm.csv).
Follows NCBI's usage guidance: one submission per 10 s, status polls no more than once a minute.
Set EMAIL below to your address before running.
Output: results/tables/blast_top_hits.csv
"""
import sys
from pathlib import Path
import json
import re
import time
import urllib.parse
import urllib.request

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import RAW, SEQS, TABLES, UA, read_fasta

BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EMAIL = "replace-with-your-email@example.org"  # NCBI asks for a contact address


def open_url(url, data=None):
    return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=120).read().decode()


def put(seq):
    q = {"CMD": "Put", "PROGRAM": "blastn", "MEGABLAST": "on", "DATABASE": "nt", "QUERY": seq,
         "HITLIST_SIZE": "15", "EMAIL": EMAIL, "TOOL": "Psubcurvata-rhodopsin-preprint-review"}
    return re.search(r"RID = (\S+)", open_url(BLAST, urllib.parse.urlencode(q).encode())).group(1)


def ready(rid):
    st = open_url(f"{BLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}")
    if "Status=FAILED" in st or "Status=UNKNOWN" in st:
        raise RuntimeError(f"BLAST {rid} failed")
    return "Status=READY" in st


def hits(rid):
    t = open_url(f"{BLAST}?CMD=Get&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Tabular&DESCRIPTIONS=15&ALIGNMENTS=15&RID={rid}")
    return [l.split("\t") for l in t.splitlines() if l and not l.startswith("#") and l.count("\t") > 8]


def titles(accs):
    q = urllib.parse.urlencode({"db": "nuccore", "id": ",".join(accs), "retmode": "json"})
    d = json.loads(open_url("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + q))["result"]
    return {d[u]["accessionversion"]: d[u]["title"] for u in d["uids"]}


def main():
    queries = dict(read_fasta(SEQS / "ssu_consensus.fasta"))
    g = pd.read_csv(TABLES / "gene_rpm.csv")
    g = g[(g.species == "P. subcurvata") & g.blast_query]
    ctg = read_fasta(RAW / "zenodo" / "psub_final.contigs.fa", set(g.contig))
    queries.update({f"{r.label} contig ({r.contig})": ctg[r.contig] for r in g.itertuples()})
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
    for name in queries:
        if not done[name]:
            rows.append(dict(query=name, subject="no hits", identity_pct=None, aligned_length=None, evalue=None))
            continue
        seen = []
        for f in done[name]:
            if f[1] in seen:
                continue
            seen.append(f[1])
            rows.append(dict(query=name, subject=f[1], identity_pct=float(f[2]), aligned_length=int(f[3]), evalue=f[10]))
            if len(seen) == 8:
                break
    df = pd.DataFrame(rows)
    t = titles(sorted(set(df.subject) - {"no hits"}))
    df["title"] = df.subject.map(t)
    df.to_csv(TABLES / "blast_top_hits.csv", index=False)
    for q, d in df.groupby("query", sort=False):
        print("==", q)
        print(d[["identity_pct", "aligned_length", "title"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
