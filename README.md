# Psubcurvata-rhodopsin-preprint-review

## Purpose

This repo reanalyzes the open data released with a bioRxiv preprint on diatom rhodopsins: Zepernick et al. (2026), doi [10.64898/2026.11.24.768933](https://doi.org/10.64898/2026.11.24.768933). It asks one question of those data: which organisms are in each RNA-seq library, and which rhodopsin genes go with them? We're grateful to the authors for sharing their raw reads and assemblies so openly, which made this possible.

It uses only openly licensed or unrestricted material: the raw reads and their metadata in NCBI SRA (BioProject [PRJNA1476717](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1476717)), the authors' coassemblies and ORF predictions on Zenodo (record [20869403](https://zenodo.org/records/20869403), CC BY 4.0), UniProt references, and NCBI GenBank and BLAST. It doesn't use the preprint's text, figures, or supplementary files.

Each library's species, light color, and iron condition come from its SRA experiment title, for example "Pseudo-nitzschia subcurvata - blue light - DFB". DFB marks the iron-limited cultures. We call the two light conditions blue and green, as SRA does.

## What the study and its data do well

- **The data are open and well labelled.** Raw reads for all 24 libraries are in SRA, each with an experiment title naming its species, light, and iron treatment, and the coassemblies and ORF predictions are on Zenodo under CC BY 4.0. That made this independent check possible.
- **The design is clean and the replicates agree.** Two species, two light colors, and two iron levels, each in triplicate. The light split in the *P. subcurvata* libraries holds in all six libraries on each side, and the *S. hyperborea* iron response below holds in every replicate.
- **The iron response of the rhodopsins is clear.** In the *S. hyperborea* cultures, where *S. hyperborea* 18S dominates, both main rhodopsins have 2.7–7.2 times more reads on average under low iron than under high iron, in both light colors, and every low-iron library exceeds every high-iron library of the same light color. The green-light *P. subcurvata* rhodopsin (k123_128084_2) is also somewhat higher under low iron on average (128 vs. 87 RPM), with overlapping replicates.
- **The green-light *P. subcurvata* rhodopsin is solid.** It's 99.7% identical to the GenBank rhodopsin of *P. subcurvata* UNC1901 and is expressed in cultures dominated by *P. subcurvata* 18S.
- **The data hold more to find.** The most highly expressed *S. hyperborea* rhodopsin has the motif of sodium-pumping rhodopsins (finding 6 below).
- **The question matters.** How polar diatoms use light-driven pumps under iron limitation and different light spectra bears on Southern Ocean productivity, and this dataset is a good resource for it.

## What the open data show

1. **Most 18S reads in the six blue-light *P. subcurvata* libraries come from another diatom.** In those libraries, 0.8–1.5% of 18S rRNA reads match *P. subcurvata* and 55–65% match the *Nitzschia* clade. In the six green-light libraries, 38–47% match *P. subcurvata* and 1.6–6.8% match the *Nitzschia* clade. By megablast, an 18S consensus built from a blue library (L_2) is 99.8% identical to an unnamed diatom (Bacillariophyta sp. W5-1) and 99.3% identical to *Nitzschia capitellata*, *N. laevis*, and *N. reversa*; one built from a green library (L_7) is 99.9% identical to *P. subcurvata* strain UNC1409.
2. **Two rhodopsins in the *P. subcurvata* coassembly split by light.** ORF k123_140558_3 has 27–737 reads per million (RPM) in blue libraries and 0–11 in green ones. ORF k123_128084_2 has 58–183 RPM in green libraries and 0–2 in blue ones. The two proteins are 88.1% identical. By megablast, the green-light contig (k123_128084) is 99.7% identical to the GenBank rhodopsin of *P. subcurvata* strain UNC1901, while the blue-light contig (k123_140558) is at most 92.5% identical to any GenBank sequence, with *Pseudo-nitzschia granii* and *P. subcurvata* rhodopsins as its closest matches.
3. **The split covers thousands of contigs, and only light.** 3,219 contigs of the *P. subcurvata* coassembly average at least 10 RPM in the blue libraries with under 1 RPM in every green library, and 1,423 show the reverse. Splitting the same libraries by iron gives 3 and 17. Plastid *psbA* follows the same pattern: the main blue *psbA* contig (k123_147945) has 2,809–4,416 RPM in blue libraries and 0–61 in green ones. By megablast it best matches *Nitzschia*-group plastid genomes (84.5–87.2% identity over about 4 kb). The top full-length *psbA* contig that's higher in green than blue libraries (k123_17863, 8–20 RPM in green libraries) instead best matches *Pseudo-nitzschia* plastid genomes (95.8%).
4. **The same pair of rhodopsins shows up in two *S. hyperborea* libraries, each with the matching organism.** The *S. hyperborea* coassembly carries exact copies of both proteins. The blue-light copy (k123_151426_2) reaches 69 RPM in library L_18, where 54% of 18S reads match the *Nitzschia* clade, and stays at 6 RPM or below elsewhere. The green-light copy (k123_127303_1) reaches 27 RPM in L_14, the *S. hyperborea* library with the most *P. subcurvata* 18S (4.3%), and stays at 3 RPM or below elsewhere. So the blue-light rhodopsin travels with the *Nitzschia*-clade diatom and the green-light one with *P. subcurvata*, in a second set of cultures.
5. **No sign of a dinoflagellate.** Across all 24 libraries, at most 0.1% of 18S reads match a dinoflagellate reference.
6. **Rhodopsin sequence features.** Both light-split rhodopsins, and the main *S. hyperborea* rhodopsin (k123_94996_1), carry the proton-pump motif (D97, T101, E108 in green proteorhodopsin numbering), leucine at the color-tuning position 105, and tryptophan where *Salinibacter ruber* xanthorhodopsin has G156, the glycine that makes room for its carotenoid antenna. The most highly expressed rhodopsin in *S. hyperborea* (k123_112997_2, 288 aa) instead has N, D, and Q at the motif positions, the pattern of sodium-pumping rhodopsins, and glycine at the G156 position. It averages 303–2,170 RPM per treatment.

## Figures

![18S composition of all 24 libraries](results/figures/ssu_read_share.png)

**Figure 1.** Share of 18S-like reads assigned to each reference group, for the first million reads of each library. A read counts toward a group when its best hit is at least 97% identical and no other group comes within 0.5 percentage points. "Ambiguous" reads tie between groups, which is common in conserved stretches of 18S. Libraries are grouped by their SRA treatment label. Made by `scripts/02_ssu_composition.py`.

![Rhodopsin and psbA expression](results/figures/rhodopsin_psbA_expression.png)

**Figure 2.** Reads per million for the expressed rhodopsins (at least 200 aa) of each coassembly (**a**, **c**) and for the expressed full-length (at least 300 aa) *psbA* ORFs of the *P. subcurvata* coassembly (**b**). Each point is one library; bars mark treatment means; zero is drawn at 0.1. Made by `scripts/05_expression.py`.

## What these data can't tell us

- **Why the blue-light cultures differ.** The reads can't distinguish a culture taken over by another diatom from a sample swap or contamination during library prep. Only culture records or the cultures themselves can.
- **Cell numbers.** 18S reads left over after polyA selection give a relative signal, not cell counts, and 18S copy number differs between species.
- **Fine taxonomy.** The 18S panel is a fixed set of 36 GenBank sequences. Reads from conserved regions often tie between diatom groups (7–37% of 18S reads per library are ambiguous). *S. hyperborea* library L_20 is unusual: 80% of its 18S-like reads match no reference at 97% or more, and we haven't identified them.
- **Read depth.** Each library is represented by its first million reads, enough for highly expressed genes but not for rare transcripts.
- **Protein function.** Residue assignments come from pairwise alignment to two reference proteins. The antenna point assumes the *S. ruber* xanthorhodopsin binding site carries over to diatom rhodopsins, which hasn't been tested.

## Data sources

| Source | What we use | License or terms |
| --- | --- | --- |
| NCBI SRA, BioProject PRJNA1476717 | Raw reads (first 1,000,000 spots per run) and experiment titles | NCBI places no restrictions on SRA data |
| Zenodo record [20869403](https://zenodo.org/records/20869403) | `psub_` and `shyp_final.contigs.fa`, `*_orfs_mgm_11.faa` | CC BY 4.0 |
| UniProt | Q2S2F8 (*S. ruber* xanthorhodopsin), Q9F7P4 (green proteorhodopsin EBAC31A08), A0T0G9 (*Phaeodactylum tricornutum* PsbA) | CC BY 4.0 |
| NCBI GenBank and BLAST | 36 18S reference sequences (listed in `scripts/02_ssu_composition.py`); megablast against nt | NCBI places no restrictions |

## Installation

```bash
git clone https://github.com/Arcadia-Science/Psubcurvata-rhodopsin-preprint-review.git
cd Psubcurvata-rhodopsin-preprint-review
mamba env create -f envs/environment.yml
mamba activate psubcurvata-review
```

## Running the analysis

Run the scripts in order from the repo root. Everything they download goes to `data/`, which git ignores. Set your email in `scripts/07_blast_checks.py` first; NCBI asks for a contact address.

```bash
python scripts/00_download_data.py   # SRA metadata, Zenodo files, UniProt references
python scripts/01_fetch_reads.py     # first 1,000,000 reads of each of the 24 libraries (about 9 GB)
python scripts/02_ssu_composition.py
python scripts/03_find_genes.py
python scripts/04_map_reads.py
python scripts/05_expression.py
python scripts/06_rhodopsin_sequences.py
python scripts/07_blast_checks.py
```

| Script | What it does | Outputs (in `results/`) |
| --- | --- | --- |
| `00_download_data.py` | Builds the library table from SRA experiment titles; downloads Zenodo files (md5-checked) and UniProt references | `tables/libraries.csv` |
| `01_fetch_reads.py` | Streams the first N reads of each run from NCBI's SRA-lite files | `data/reads/` only |
| `02_ssu_composition.py` | Assigns 18S reads to reference groups; builds 18S consensus sequences for one blue and one green *P. subcurvata* library | `tables/ssu_read_counts.csv`, `sequences/ssu_consensus.fasta`, `figures/ssu_read_share.png` |
| `03_find_genes.py` | Finds rhodopsin and *psbA* ORFs in each coassembly with DIAMOND | `tables/gene_candidates.csv` |
| `04_map_reads.py` | Maps each library to its species' coassembly with minimap2 and counts reads per contig | `tables/mapping_summary.csv` |
| `05_expression.py` | Reads per million for candidate genes; counts contigs that switch with light or iron | `tables/gene_rpm.csv`, `tables/switch_contig_counts.csv`, `figures/rhodopsin_psbA_expression.png` |
| `06_rhodopsin_sequences.py` | Pairwise identity and key residues of the expressed rhodopsins | `sequences/rhodopsins.faa`, `tables/rhodopsin_pairwise_identity.csv`, `tables/rhodopsin_key_residues.csv` |
| `07_blast_checks.py` | Megablast of the 18S consensus sequences and key contigs against nt | `tables/blast_top_hits.csv` |

## Compute

We ran the full pipeline on a Linux machine with 2 CPU cores and 8 GB of memory in about 25 minutes, most of it streaming reads and mapping. Software versions: Python 3.13, pandas 3.1, sra-tools 3.4.1, minimap2 2.31, samtools 1.25, DIAMOND 2.2.9, parasail 1.3.4.

## Authors

- Cameron MacQuarrie (Arcadia Science) conceived and directed this reanalysis.
- Claude Opus 5.5 (Anthropic), using the Claude Science plugin, did the analysis described under AI use.

## Citation

If you use this reanalysis, please also cite the original work and data:

- Zepernick et al. (2026). Preprint on bioRxiv. https://doi.org/10.64898/2026.11.24.768933
- Zepernick, B. (2026). Southern Ocean Diatom Isolate Transcriptomic Coassemblies [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20869403. Licensed under CC BY 4.0.
- Raw reads: NCBI SRA BioProject PRJNA1476717.

## AI use

This analysis was carried out with Claude Opus 5.5 (Anthropic), using the Claude Science plugin, under the direction of Cameron MacQuarrie. Claude retrieved the data, wrote and ran the analysis code, made the figures, and drafted this README. Every number reported here comes from the scripts in this repo, and rerunning them reproduces the outputs in `results/`.

## Contributing

Questions, corrections, and pull requests are welcome, especially from the preprint's authors. Please open an issue.

## License

The code in `scripts/` is released under the MIT License (see `LICENSE`). The rhodopsin sequences in `results/sequences/rhodopsins.faa` and the gene tables in `results/tables/` are derived from the Zenodo record above, which is licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); we extracted, translated and aligned sequences and counted reads against them. Please cite that record if you use them.
