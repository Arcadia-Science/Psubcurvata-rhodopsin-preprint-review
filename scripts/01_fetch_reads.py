"""Stream the first N spots of every library from NCBI's SRA-lite files.

Uses fastq-dump on the NCBI-hosted SRA-lite URL (found with NCBI's locate service), so no
full download is needed. Each library is written to data/reads/<library>.fa.
Requires sra-tools on PATH (see envs/environment.yml).
"""
import sys
from pathlib import Path
import argparse
import json
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find common.py
from common import UA, libraries, reads_path, run


def sralite_url(acc):
    q = f"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={acc}&accept-alternate-locations=yes"
    d = json.load(urllib.request.urlopen(urllib.request.Request(q, headers=UA), timeout=60))
    for f in d["result"][0]["files"]:
        if f["name"].endswith(("sralite", ".lite")):  # NCBI names these files either way
            for loc in f["locations"]:
                if loc.get("service") == "ncbi":
                    return loc["link"]
    raise SystemExit(f"No NCBI-hosted SRA-lite file found for {acc}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spots", type=int, default=1_000_000, help="spots to stream per library")
    ap.add_argument("--libs", nargs="*", help="library names (default: all 24)")
    args = ap.parse_args()
    lib = libraries()
    if args.libs:
        lib = lib[lib.library.isin(args.libs)]
    for r in lib.itertuples():
        out = reads_path(r.library)
        if out.exists() and out.stat().st_size > 0:
            print("have", out.name)
            continue
        tmp = out.with_suffix(".part")
        run(f'fastq-dump -X {args.spots} --fasta 0 --stdout "{sralite_url(r.run)}" > {tmp}')
        tmp.rename(out)


if __name__ == "__main__":
    main()
