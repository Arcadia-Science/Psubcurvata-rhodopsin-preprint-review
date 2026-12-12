# Reanalysis of the deposited reads and assemblies for Zepernick et al. 2026

Preprint: bioRxiv [10.64898/2026.11.24.768933](https://doi.org/10.64898/2026.11.24.768933) (CC BY-NC-ND; cited only, no content reproduced).
Data: raw reads in NCBI SRA BioProject [PRJNA1476717](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1476717); coassemblies and ORF predictions from Zepernick 2026, Zenodo [10.5281/zenodo.20869403](https://doi.org/10.5281/zenodo.20869403), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: sequences searched, aligned, and used as a reference for counting a subsample of the SRA reads; not reviewed or endorsed by the original authors.

We thank the authors for making their reads and assemblies openly available, which made this reanalysis possible. What follows is our reading of the deposited files with one set of methods. It may differ from the authors' results for reasons we can't see from the deposit alone, and we've listed the questions we would most like to ask them.

## Strengths

- **An important question.** How light quality and iron availability together shape rhodopsin use bears on how diatoms persist in the iron-limited Southern Ocean, and the two-species, two-light, two-iron design addresses it directly.
- **Open, well-labelled data.** Raw reads for all 24 libraries are in SRA, each with an experiment title naming its species, light, and iron treatment, and the coassemblies and ORF predictions are on Zenodo under CC BY 4.0. Many transcriptome studies share only processed tables.
- **Consistent replicates.** Each treatment has three biological replicates, and the patterns below hold across them: the light split in the *P. subcurvata* libraries holds in all six libraries on each side.
- **A clear iron response.** In the *S. hyperborea* cultures, where *S. hyperborea* 18S dominates, both main rhodopsins (k123_94996_1 and k123_112997_2) have 2.7 to 7.2 times more reads on average under low iron than under high iron, in both light colors, and every low-iron library exceeds every high-iron library of the same light color.
- **A solid *P. subcurvata* rhodopsin.** The green-light rhodopsin (k123_128084_2) is 99.7% identical to the GenBank rhodopsin of *P. subcurvata* strain UNC1901 and is expressed in cultures dominated by *P. subcurvata* 18S.
- **More to find in the data.** The most highly expressed *S. hyperborea* rhodopsin has the motif of sodium-pumping rhodopsins (see below).

## What was analysed

SRA BioProject PRJNA1476717 holds 24 RNA-seq runs, 12 per species. Each run's experiment title gives its species, light color (blue or green, as SRA labels them), and iron condition (DFB for iron-limited, Fe for iron-replete). We streamed the first million reads of each run. The Zenodo record holds one coassembly and one set of ORF predictions per species.

- **18S composition.** Reads were mapped with minimap2 to 36 GenBank 18S sequences in eight groups. A read was assigned to a group when its best hit was at least 97% identical over at least 100 bp and no other group came within 0.5 percentage points. Reads that tied between groups are counted as ambiguous. Consensus 18S sequences from one blue (L_2) and one green (L_7) *P. subcurvata* library were checked by megablast against nt.
- **Genes.** Rhodopsin and *psbA* ORFs were found in the Zenodo ORFs with DIAMOND, using *Salinibacter ruber* xanthorhodopsin, green proteorhodopsin EBAC31A08, and *Phaeodactylum tricornutum* PsbA from UniProt.
- **Expression.** Each library's reads were mapped with minimap2 to its species' coassembly. A read counted toward a contig when its primary alignment covered at least 60 bp at 95% identity or more. Counts are reported as reads per million (RPM).

![18S composition of all 24 libraries](figures/ssu_read_share.png)

**Figure 1.** Share of 18S-like reads in each library assigned to each reference group. Libraries are grouped by their SRA treatment label. "Ambiguous" reads tie between groups, which is common in conserved stretches of 18S.

![Rhodopsin and psbA expression](figures/rhodopsin_psbA_expression.png)

**Figure 2.** Reads per million for the expressed rhodopsins (at least 200 aa) of each coassembly (**a**, **c**) and the expressed full-length *psbA* ORFs (at least 300 aa) of the *P. subcurvata* coassembly (**b**). Each point is one library; bars mark treatment means; zero is drawn at 0.1.

## Observations

**Most 18S reads in the blue-light *P. subcurvata* libraries come from another diatom.** In the six blue-light libraries, 0.8 to 1.5% of 18S reads match *P. subcurvata* and 55 to 65% match the *Nitzschia* clade. In the six green-light libraries, 38 to 47% match *P. subcurvata* and 1.6 to 6.8% match the *Nitzschia* clade. The L_2 consensus is 99.8% identical to an unnamed diatom (Bacillariophyta sp. W5-1) and 99.3% identical to *Nitzschia capitellata*, *N. laevis*, and *N. reversa*. The L_7 consensus is 99.9% identical to *P. subcurvata* strain UNC1409.

**Thousands of contigs switch with light, almost none with iron.** In the *P. subcurvata* coassembly, 3,219 contigs average at least 10 RPM in blue libraries with under 1 RPM in every green library, and 1,423 show the reverse. Splitting the same libraries by iron gives 3 and 17. The main blue-light *psbA* contig (k123_147945; 2,809 to 4,416 RPM in blue libraries, 0 to 61 in green) best matches *Nitzschia*-group plastid genomes (84.5 to 87.2% identity over about 4 kb). The top full-length *psbA* contig that is higher in green libraries (k123_17863; 8 to 20 RPM) best matches *Pseudo-nitzschia* plastid genomes (95.8%).

**Two rhodopsins split by light.** ORF k123_140558_3 has 27 to 737 RPM in blue libraries and 0 to 11 in green. ORF k123_128084_2 has 58 to 183 RPM in green libraries and 0 to 2 in blue. The proteins are 88.1% identical. By megablast, the green-light contig is 99.7% identical to the GenBank rhodopsin of *P. subcurvata* UNC1901, and the blue-light contig is at most 92.5% identical to any GenBank sequence, closest to *Pseudo-nitzschia granii* and *P. subcurvata* rhodopsins.

**Each rhodopsin follows its organism in the *S. hyperborea* libraries too.** The *S. hyperborea* coassembly carries exact copies of both proteins. The blue-light copy (k123_151426_2) reaches 69 RPM in library L_18, the one *S. hyperborea* library where most 18S reads (54%) match the *Nitzschia* clade, and stays at 6 RPM or below elsewhere. The green-light copy (k123_127303_1) reaches 27 RPM in L_14, the *S. hyperborea* library with the most *P. subcurvata* 18S (4.3%), and stays at 3 RPM or below elsewhere.

**No sign of a dinoflagellate.** In all 24 libraries, at most 0.1% of 18S reads match a dinoflagellate reference.

**Rhodopsin sequence features.** Aligned to green proteorhodopsin and *S. ruber* xanthorhodopsin, both light-split rhodopsins and the main *S. hyperborea* rhodopsin (k123_94996_1) have the proton-pump residues D97, T101, and E108, leucine at the color-tuning position 105, and tryptophan at the position of xanthorhodopsin G156, the glycine that leaves room for its carotenoid antenna. The most highly expressed *S. hyperborea* rhodopsin (k123_112997_2, 288 aa; 303 to 2,170 RPM per treatment mean) instead has N, D, and Q at the motif positions, the pattern of sodium-pumping rhodopsins, and glycine at the G156 position.

## Questions for the authors

- Were the blue-light *P. subcurvata* cultures checked for identity at harvest, for example by microscopy or by 18S or *rbcL* PCR? Is archived material available?
- Did the blue and green cultures start from the same stock, and were the stocks clonal?
- Is library L_18 from a culture that also contained the *Nitzschia*-like diatom?
- What makes up library L_20, where 80% of 18S-like reads match none of our references?
- Could the per-library count tables be shared under an open license, so the two analyses can be compared directly?

## Limits of this reanalysis

- One million reads per library, enough for highly expressed genes but not for rare transcripts.
- Residual 18S reads in polyA-selected RNA-seq give a relative signal, not cell counts, and 18S copy number differs between species.
- A fixed panel of 36 18S references; 7 to 37% of 18S reads per library are ambiguous between groups.
- The reads can't tell whether another diatom in the non-axenic cultures came to dominate under blue light, or whether the difference arose during sample handling or library prep. Only the authors' records or the cultures themselves can.
- Residue assignments come from pairwise alignment to two reference proteins. Whether tryptophan at the G156 position blocks an antenna in these diatom rhodopsins hasn't been tested.
