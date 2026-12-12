# Reanalysis of deposited RNA-seq reads and assemblies: polar diatom rhodopsin preprint

Code and results from our reading of the bioRxiv preprint
**"Spectral tuning of proton-pumping rhodopsins underscores distinct light adaptations in polar diatoms"**
(Zepernick et al. 2026, [doi:10.64898/2026.11.24.768933](https://doi.org/10.64898/2026.11.24.768933)).
The analysis uses only data the authors shared openly: raw reads in NCBI SRA ([PRJNA1476717](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1476717)) and coassemblies on Zenodo ([doi:10.5281/zenodo.20869403](https://doi.org/10.5281/zenodo.20869403), CC BY 4.0). We thank them for sharing the data.

**Contributors:** Cameron MacQuarrie (Arcadia Science), with analysis code written and run with Claude Opus 5.5 (Anthropic) using the Claude Science plugin.

We share this in the spirit of open science. When authors share their data, others can look at it closely, comment publicly and build on it. That kind of open exchange helps the whole community strengthen the science, and we hope this reanalysis is useful to the authors and to other readers.

## Summary of observations

The full write-up, including questions for the authors, is in [`results/REPORT.md`](results/REPORT.md). These are observations from one set of methods applied to the deposited files. The authors may have context we don't, especially on how the cultures were grown and handled.

**Strengths**
- **An important question:** how light quality and iron together shape rhodopsin use in Southern Ocean diatoms, tested with a clean two-species, two-light, two-iron design in triplicate.
- **Open data.** All 24 libraries are in SRA with their treatments in the titles, and the coassemblies are on Zenodo under CC BY 4.0, which made this check possible.
- **A clear iron response.** In *S. hyperborea*, both main rhodopsins have 2.7–7.2 times more reads under low iron, and every low-iron replicate exceeds every high-iron replicate of the same light color.
- **A solid *P. subcurvata* rhodopsin.** The green-light rhodopsin is 99.7% identical to the GenBank *P. subcurvata* UNC1901 rhodopsin.
- **More to find.** The most highly expressed *S. hyperborea* rhodopsin has the motif of sodium-pumping rhodopsins.

**Open points**
- **Which diatom dominates under blue light.** In the six blue-light *P. subcurvata* libraries, 0.8–1.5% of 18S reads match *P. subcurvata* and 55–65% match the *Nitzschia* clade, compared with 38–47% *P. subcurvata* under green light.
- **Which organism each rhodopsin comes from.** The blue-light rhodopsin is at most 92.5% identical to any GenBank sequence. In the *S. hyperborea* libraries, copies of the blue-light and green-light rhodopsins are each expressed only in the one library that carries the matching organism's 18S.

## Layout

```
scripts/
  common.py                 paths, library table, helpers
  00_download_data.py       SRA metadata -> libraries.csv; Zenodo files (md5-checked); UniProt references
  01_fetch_reads.py         first 1,000,000 reads of each SRA run
  02_ssu_composition.py     18S reads per reference group -> ssu_read_counts.csv, ssu_consensus.fasta, ssu_read_share.png
  03_find_genes.py          rhodopsin and psbA ORFs with DIAMOND -> gene_candidates.csv
  04_map_reads.py           reads per contig with minimap2 -> mapping_summary.csv
  05_expression.py          reads per million, light- and iron-specific contigs -> gene_rpm.csv,
                            switch_contig_counts.csv, rhodopsin_psbA_expression.png
  06_rhodopsin_sequences.py identity and key residues -> rhodopsins.faa, rhodopsin_pairwise_identity.csv,
                            rhodopsin_key_residues.csv
  07_blast_checks.py        megablast of 18S consensus and key contigs -> blast_top_hits.csv
results/
  REPORT.md                 observations, questions for the authors, limits
  tables/  figures/  sequences/
environment.yml
LICENSE                     MIT (code)
```

## Reproducing

1. Create the environment: `conda env create -f environment.yml && conda activate psubcurvata-review`.
2. Set your email in `scripts/07_blast_checks.py`; NCBI asks for a contact address.
3. Run the scripts in order from the repository root. Downloads go to `data/`, which git ignores; the reads take about 9 GB.

```bash
for s in scripts/0*.py; do python "$s"; done
```

The whole pipeline takes about 25 minutes on 2 CPUs and 8 GB of memory, most of it streaming and mapping reads. Software versions we used: Python 3.13, pandas 3.1, sra-tools 3.4.1, minimap2 2.31, samtools 1.25, DIAMOND 2.2.9, parasail 1.3.4.

## Method in brief

The analysis code was written and run with Claude Opus 5.5 (Anthropic), using the Claude Science plugin.

- **Treatments:** species, light color and iron condition come from each run's SRA experiment title.
- **Reads:** the first 1,000,000 spots of each run, streamed from NCBI's SRA-lite files.
- **18S composition:** `minimap2 -x sr` against 36 GenBank 18S sequences in eight groups. A read counts toward a group at ≥ 97% identity over ≥ 100 bp when no other group comes within 0.5 percentage points; otherwise it is ambiguous.
- **Genes:** DIAMOND blastp (`--more-sensitive`, e-value ≤ 1e-10) of the Zenodo ORFs against UniProt Q2S2F8, Q9F7P4 and A0T0G9.
- **Expression:** `minimap2 -x sr` to each species' coassembly; a read counts at ≥ 95% identity over ≥ 60 bp. Reported as reads per million.
- **Residues:** global alignment (BLOSUM62) to green proteorhodopsin and *S. ruber* xanthorhodopsin.

## Limitations

- One million reads per library covers highly expressed genes but not rare transcripts.
- Residual 18S reads in polyA-selected RNA-seq give relative signal, not cell counts.
- The reads can't tell whether another diatom in the non-axenic cultures came to dominate under blue light, or whether the difference arose during sample handling or library prep. Only the authors' records or the cultures themselves can.
- In library L_20, 80% of 18S-like reads match none of our references.

## Data sources and licensing

| Source | License / terms | How it is used here |
|---|---|---|
| Preprint text, figures and supplementary files | CC BY-NC-ND 4.0 (bioRxiv) | Cited only. No text, figures, supplementary data or values from them are reproduced or analysed |
| Raw reads and metadata, NCBI SRA PRJNA1476717 | Public NCBI data | Reanalysed; treatment labels taken from experiment titles. Reads not copied here because of their size |
| Coassemblies and ORF predictions, Zenodo 20869403 (Zepernick 2026) | CC BY 4.0 | Reanalysed with attribution; derived tables, sequences and figures included. Files not copied here because of their size |
| UniProt Q2S2F8, Q9F7P4, A0T0G9 | CC BY 4.0 | Reference sequences; Q2S2F8 and Q9F7P4 included in `results/sequences/rhodopsins.faa` |
| NCBI GenBank 18S sequences and BLAST | Public NCBI data | Not redistributed; downloaded by the scripts |

**This repository's license.** Code in `scripts/` is under the MIT license (see [`LICENSE`](LICENSE)). The tables, figures, sequences and report in `results/` are adaptations of CC BY 4.0 data and are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

**Attribution for the derived results.** The tables, figures and sequences in `results/` are adapted from "Southern Ocean Diatom Isolate Transcriptomic Coassemblies" by Brittany Zepernick, Zenodo, [doi:10.5281/zenodo.20869403](https://doi.org/10.5281/zenodo.20869403), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), together with reads from NCBI SRA BioProject PRJNA1476717 and reference sequences from UniProt (CC BY 4.0). Changes made: ORFs were searched and aligned, contigs were used as references for counting a subsample of the SRA reads, and results were summarized per library. The original authors have not reviewed or endorsed this reanalysis.
