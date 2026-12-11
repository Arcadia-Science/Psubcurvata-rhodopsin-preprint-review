# Psubcurvata-rhodopsin-preprint-review

## Purpose

This repo holds the code and results behind our review of the bioRxiv preprint by Zepernick et al., ["Spectral tuning of proton-pumping rhodopsins underscores distinct light adaptations in polar diatoms"](https://doi.org/10.64898/2026.11.24.768933) (v1, 26 November 2026). We reanalyzed the authors' public data: the supplemental tables, the Zenodo coassemblies, and the raw reads in SRA. The aim is to check the preprint's main claims and give the authors something concrete to work from. Our comments on the preprint are in [`docs/biorxiv_comments.md`](docs/biorxiv_comments.md), and longer review notes are in [`docs/review.md`](docs/review.md).

The authors deserve credit for making this possible: assemblies, ORF predictions, per-gene expression, and raw reads are all public.

## Main findings

1. **The *Pseudo-nitzschia subcurvata* blue/red cultures look like a different diatom.** In the green libraries, 18S reads in the raw data match *P. subcurvata*, and their consensus is 99.7% identical to the authors' own UNC1901 18S (GenBank OM993293). In the blue/red libraries, only about 2% of 18S reads match *P. subcurvata*. Most match the *Nitzschia* clade, with a consensus 99.2–99.8% identical to *Nitzschia* species. The main blue/red plastid contig also best matches *Nitzschia* plastid genomes.
2. **Thousands of *P. subcurvata* genes switch fully with light, and none with iron.** About 3,800 genes are on (TPM ≥10) in all six blue/red libraries and off (TPM ≤1) in all six green libraries, and about 2,800 show the reverse. This includes chloroplast-encoded *psbA*. The same test gives zero for iron, and zero for light or iron in *Synedra hyperborea*.
3. **Ps_PPR2 is probably not a *P. subcurvata* gene.** It reaches about 836 TPM in libraries where *P. subcurvata* is about 2% of 18S reads. Its contig is about 92% identical to *Pseudo-nitzschia* rhodopsins in GenBank. By contrast, Ps_PPR1 is 99.7% identical to the authors' deposited UNC1901 rhodopsin (OQ799912).
4. **The sequences argue against a carotenoid antenna.** All three PPRs carry tryptophan at the *Salinibacter ruber* xanthorhodopsin G156 position, where a bulky residue blocks carotenoid binding. In the authors' own tests, low-iron diadinoxanthin and diatoxanthin differences between light colors aren't significant (*p* = 0.116 and 0.106).
5. ***S. hyperborea* expresses a second rhodopsin that the preprint doesn't mention.** k123_112997_2 runs at about twice the level of Sh_PPR and tracks it (*r* = 0.99). It has an NDQ motif, typical of sodium-pumping rhodopsins, and glycine at the G156 position.

A note on taxonomy labels: by the supplement's own gene labels, about half of the blue/red *P. subcurvata* transcripts are "dinoflagellate," mostly *Kryptoperidinium*. The 18S data don't support a dinoflagellate: no 18S read matches a dinoflagellate at 97% identity or more, and reads whose best hit is a dinoflagellate at any identity are 1–2% of 18S-like reads in both light colors. Our explanation is that reference transcriptomes of dinoflagellates carrying a *Nitzschia*-like diatom endosymbiont contain that diatom's genes under a dinoflagellate name. The scripts label this group "Dinoflagellate (label)".

![Share of 18S-like reads in raw SRA data matching each reference group, for three blue/red and three green P. subcurvata libraries.](results/figures/ssu_read_share.png)

**Figure 1.** 18S-like reads among the first 400,000 spots of six *P. subcurvata* libraries in SRA, mapped to a fixed panel of 18S references. Bars show the share of 18S-like reads whose best hit is at least 97% identical to each reference group.

## Installation and setup

The code runs on Linux or macOS with conda (or mamba).

```bash
git clone https://github.com/Arcadia-Science/Psubcurvata-rhodopsin-preprint-review.git
cd Psubcurvata-rhodopsin-preprint-review
mamba env create -f envs/environment.yml
conda activate subcurvata-review
```

## Data

The preprint and its supplement aren't redistributed here. The supplement is CC BY-NC-ND 4.0, which doesn't allow sharing adapted material, so files computed from it (marked † below) are generated locally when you run the scripts and are ignored by git. The text of this README and of `docs/` does cite individual values from the supplement, such as TPM values and the authors' *p*-values, to support the review. `scripts/00_download_data.py` fetches every input into `data/raw/`, which is also ignored by git.

| Source | What | License | How it's fetched |
|---|---|---|---|
| [bioRxiv supplement](https://www.biorxiv.org/content/10.64898/2026.11.24.768933v1.supplementary-material) | Supplemental figures (media-1.zip) and tables (media-2.zip) | CC BY-NC-ND 4.0 | bioRxiv often blocks scripted downloads; if the script can't fetch them, download both files in a browser into `data/raw/biorxiv/` |
| [Zenodo 20869403](https://doi.org/10.5281/zenodo.20869403) | Authors' coassemblies and ORF proteins for both species | CC BY 4.0 | Script, checked against Zenodo's md5 sums |
| [SRA BioProject PRJNA1476717](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1476717) | Raw reads for the 24 libraries | Public | `07_sra_18s_check.py` streams the first 400,000 spots per library from NCBI's SRA-lite files |
| UniProt [Q2S2F8](https://www.uniprot.org/uniprotkb/Q2S2F8), [Q9F7P4](https://www.uniprot.org/uniprotkb/Q9F7P4) | *S. ruber* xanthorhodopsin, green proteorhodopsin EBAC31A08 | CC BY 4.0 | Script |
| NCBI nuccore and BLAST | 18S reference panel (accessions listed in `07_sra_18s_check.py`), nt database | Public | Scripts, through NCBI's E-utilities and BLAST URL API |

The preprint's text gives BioProject PRJNA476717, which doesn't resolve; Supplemental Table 1V lists PRJNA1476717.

## Overview

### Description of the folder structure

```
scripts/      analysis scripts, run in numbered order; common.py holds shared paths and helpers
results/
  tables/     CSV outputs (listed below)
  figures/    PNG figures
  sequences/  rhodopsin proteins (from the authors' Zenodo ORFs) and 18S consensus sequences
docs/         review notes and draft bioRxiv comments
envs/         conda environment
data/         downloads and intermediate files (created by the scripts; not tracked)
```

### Running the analysis

```bash
python scripts/00_download_data.py     # about 480 MB from Zenodo, plus the bioRxiv supplement
python scripts/01_parse_supplement.py
python scripts/02_library_composition.py
python scripts/03_light_switch_genes.py
python scripts/04_rhodopsin_expression.py
python scripts/05_rhodopsin_sequences.py
python scripts/06_reported_stats.py
python scripts/07_sra_18s_check.py      # streams about 900 MB of reads from SRA
python scripts/08_blast_checks.py       # NCBI BLAST; set your email in the script first
```

Scripts 00–06 run in a couple of minutes. Script 07 takes a few minutes, mostly streaming reads. Script 08 depends on NCBI's queue and usually takes 2–10 minutes.

### Methods and outputs

| Script | What it does | Outputs (in `results/`; † generated locally, not committed) |
|---|---|---|
| `01_parse_supplement.py` | Reads Supplemental Tables 1A–1C (statistics), 1E–1F (per-gene TPM with annotations and EUKulele lineage), and 1V (SRA accessions) | `tables/reported_anova.csv`†, `tables/reported_tukey.csv`† |
| `02_library_composition.py` | Sums TPM by lineage group (*Pseudo-nitzschia*, other diatom, dinoflagellate label, ciliate, other) for each library | `tables/taxon_share_psub.csv`†, `tables/taxon_share_shyp.csv`†, `figures/library_composition_and_switch_genes.png`† |
| `03_light_switch_genes.py` | Counts genes with TPM ≥10 in all six libraries on one side of a factor and ≤1 in all six on the other, for light and for iron, in both species | `tables/switch_gene_counts.csv`†, `tables/switch_genes_psub_light.csv`†, `tables/psbA_contigs_psub.csv`† |
| `04_rhodopsin_expression.py` | TPM of every rhodopsin-annotated gene and of genes the preprint discusses; recomputes the quoted fold changes | `tables/rhodopsin_expression.csv`†, `tables/key_gene_means.csv`†, `tables/rhodopsin_fold_changes.csv`† |
| `05_rhodopsin_sequences.py` | Global pairwise alignment (parasail, BLOSUM62) of the PPRs and the second *S. hyperborea* rhodopsin; maps proteorhodopsin positions 97, 101, 105, 108 and 231, and xanthorhodopsin position 156 | `sequences/rhodopsins.faa`, `tables/rhodopsin_pairwise_identity.csv`, `tables/rhodopsin_key_residues.csv` |
| `06_reported_stats.py` | Lists the authors' own ANOVA and Tukey results that the review discusses, beside what the text says | `tables/stats_checks.csv`† |
| `07_sra_18s_check.py` | Streams reads from six *P. subcurvata* libraries, maps them to a fixed 18S panel with minimap2, counts best hits at ≥97% identity, and builds 18S consensus sequences with SAMtools | `tables/ssu_read_counts.csv`, `sequences/ssu_consensus.fasta`, `figures/ssu_read_share.png` |
| `08_blast_checks.py` | Megablast against NCBI nt for the 18S consensus sequences, the main blue/red plastid contig, and the Ps_PPR1 and Ps_PPR2 contigs | `tables/blast_top_hits.csv` |

### Limitations

- The 18S check covers 6 of the 12 *P. subcurvata* libraries (3 blue/red, 3 green) and none of the *S. hyperborea* libraries. It uses the first 400,000 spots of each library, which is several thousand 18S-like reads per library, and a fixed reference panel.
- Residual 18S reads in polyA-selected RNA-seq give a relative signal, not cell counts.
- The data can't tell a culture taken over by another diatom apart from a sample swap or contamination during library prep or upload. Only the authors' records or the cultures themselves can. The consensus BLAST in script 08 is what names the organism, independently of the panel.
- 18S can't tell a free-living *Nitzschia* from a *Nitzschia*-like endosymbiont. Because dinoflagellate 18S doesn't differ between light colors, a free-living diatom is the simpler explanation, but microscopy or PCR on the cultures would settle it.
- Assigning Ps_PPR2 to the *Nitzschia*-like diatom is an inference from expression and sequence similarity, not a direct test.
- The antenna argument assumes that the *S. ruber* xanthorhodopsin carotenoid-binding site carries over to diatom rhodopsins, which hasn't been tested.
- We used the authors' TPM values and gene taxonomy as published; we didn't re-map reads or re-run differential expression.
- NCBI's nt database changes over time, so BLAST hit lists may shift slightly.

### Compute specifications

Developed and run on a Linux cloud machine with 2 CPU cores, Python 3.13, pandas 3.1, sra-tools 3.4, minimap2, and SAMtools.

## AI use

This review was carried out with Claude Opus 5.5 (Anthropic), using the Claude Science plugin, under the direction of Cameron MacQuarrie. Claude retrieved the data, wrote and ran the analysis code, made the figures, and drafted the README, the review notes, and the suggested bioRxiv comments. Every number reported here comes from the scripts in this repo, and rerunning them reproduces the outputs in `results/`.

## Contributing

Questions, corrections, and pull requests are welcome, especially from the preprint's authors. Please open an issue.

## License

The code in `scripts/` is released under the MIT License (see `LICENSE`). The MIT License doesn't cover anything from the preprint or its supplement. Values from the supplement cited in this README and in `docs/` remain the authors' work under CC BY-NC-ND 4.0; please cite Zepernick et al. for them.

Derived sequences in `results/sequences/rhodopsins.faa` come from the authors' Zenodo record (CC BY 4.0); please cite Zepernick et al. if you use them.
