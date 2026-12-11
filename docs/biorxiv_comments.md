# Draft comments for the bioRxiv full-text tab

These are the suggested comments, grouped by the part of the preprint they respond to. The phrases to highlight in the bioRxiv full-text tab are left out here because they quote the preprint, which is CC BY-NC-ND. Numbers come from the scripts in this repo; see the [README](../README.md) for which script produces each one.

## General comment


Thank you for this preprint, and for posting the assemblies, ORF predictions, per-gene TPM tables, and raw reads. Having all of that public made it possible to really dig into the data, which is rare and appreciated. The question of how light quality and iron limitation together shape rhodopsin use is a great one. I spent some time with the supplementary tables and the SRA reads and left a few questions and observations below, mostly about the *P. subcurvata* blue/red cultures. I hope they're useful, and the code is here: https://github.com/Arcadia-Science/Psubcurvata-rhodopsin-preprint-review

## Growth conditions (Methods, growth assays)


It's great to see custom LED banks with verified spectra. One thing I wondered about: the treatments were matched for photon flux (10 µmol photons m⁻² s⁻¹), but chlorophyll absorbs 440 nm and 660 nm light much more strongly than 530 nm. Could the green cultures have had a lower effective light dose for photosynthesis than the blue/red cultures? If so, some light-color effects (higher DD and DT under blue/red, or faster *S. hyperborea* growth under blue/red at low iron) might partly reflect absorbed light rather than spectrum. Absorption-weighted irradiance or a light curve could help separate the two. Also, was each light color in its own light bank? Mentioning that would help readers.

## Transcriptomes split by light (Results)


This is a striking result, and it made me curious enough to look at the per-gene TPM in Supplemental Table 1E. About 3,800 genes are expressed (TPM ≥10) in all six blue/red libraries and essentially absent (TPM ≤1) in all six green libraries, and about 2,800 show the reverse. The same test by iron finds none, and *S. hyperborea* shows none for light or iron. This includes chloroplast-encoded *psbA*: the main *psbA* contig averages about 546 TPM under blue/red and 1.5 under green, where a different *psbA* contig is expressed instead. Is it possible that the different light dose allowed a "contaminant" in the non-axenic culture to outcompete *P. subcurvata* and take over the blue/red cultures?

## Non-axenic isolates (Methods, transcriptome assembly)


Following up on that, I streamed about 400,000 reads from each of three blue/red libraries (L_1, L_2, L_3) and three green libraries (L_7, L_8, L_9) from SRA and mapped the leftover 18S reads.

- **Green libraries:** most 18S reads match *P. subcurvata* at 97% identity or better. The consensus is 99.7% identical to your deposited UNC1901 18S (OM993293).
- **Blue/red libraries:** only about 2% of 18S reads match *P. subcurvata*. Most match the *Nitzschia* clade, with a consensus 99.2–99.8% identical to *N. laevis*, *N. reversa*, and relatives. The main blue/red plastid contig also best matches *Nitzschia* plastid genomes.
- **EUKulele labels:** summed over Table 1E, the blue/red libraries are about 1–2% *Pseudo-nitzschia*, compared with about 45–55% in the green libraries.

In case it's useful: many blue/red genes carry dinoflagellate labels (*Kryptoperidinium*), but the 18S doesn't support a dinoflagellate. My guess is that dinoflagellate reference transcriptomes with a *Nitzschia*-like diatom endosymbiont carry that diatom's genes under a dinoflagellate name. Would it be possible to check the blue/red cultures, or archived material, by microscopy or by 18S or *rbcL* PCR?

## Ps_PPR2 (Results)


Finding a second, closely related rhodopsin is exciting. Given the 18S result above, is it possible Ps_PPR2 comes from the *Nitzschia*-like diatom rather than *P. subcurvata*? Ps_PPR2 reaches about 840 TPM in libraries where *P. subcurvata* 18S is about 2% of reads. By BLASTn, Ps_PPR1 matches your deposited UNC1901 rhodopsin (OQ799912) at 99.7%, while Ps_PPR2's best hits are *Pseudo-nitzschia* rhodopsins at about 92%, which would also fit a rhodopsin from a related diatom in the same family. Amplifying Ps_PPR2 from a clonal *P. subcurvata* culture would be a nice way to confirm either way.

## Specialist vs. generalist (Discussion)


I really like this framing. If the blue/red *P. subcurvata* cultures turn out to be mostly another diatom, the specialist pattern could instead reflect two organisms, each with one rhodopsin. It might be worth softening this until the culture identity is confirmed.

## Growth statistics (Results)


A small thing I noticed: the text says *P. subcurvata* growth did not vary with iron (*p* > 0.273), but Supplemental Table 1A shows an iron main effect (*p* = 0.007, 71% of variance); the *p* > 0.273 seems to come from the pairwise Tukey tests. It might help to report both the main effects and pairwise comparisons, and whether the ANOVA treated replicates as matched. Per-replicate values in the supplement would also be really useful, since it currently has the ANOVA outputs.

## Chlorophyll statistics (Results)


A related note: for *P. subcurvata* chlorophyll a per carbon, Table 1A lists light at *p* = 0.002 and iron at *p* = 0.054, so light looks like the stronger factor for this species.

## DD and DT (Results)


The diadinoxanthin antenna is a creative idea. Checking Supplemental Table 1C, the low-iron blue/red vs. green comparisons for *P. subcurvata* are *p* = 0.116 (DD) and *p* = 0.106 (DT), and the *S. hyperborea* DT comparison under high iron is *p* = 0.455. Since the antenna hypothesis rests mostly on the low-iron comparison, could you clarify which comparisons support DD and DT being the only pigments that increased? Higher DD and DT under blue/red would also fit the classic response to more absorbed light (see my comment on the growth conditions), which might be worth discussing as an alternative.

## Tryptophan at the G156 position (Discussion)


Thanks for being upfront about the tryptophan. I aligned all three PPRs to the *S. ruber* xanthorhodopsin (UniProt Q2S2F8) and also find W at the G156 position. Since a bulky residue there blocks carotenoid binding in characterized xanthorhodopsins (Balashov et al. 2005; Chazan et al. 2023), a direct binding or energy-transfer test (for example, reconstitution with DD or DT, or a W-to-G mutant) would really strengthen this section. Were the AlphaFold 3 models run without retinal and carotenoid? I'd be curious whether the fenestration holds with ligands included.

## Sh_PPR (Results)


A small detail: from Table 1F, Sh_PPR averages about 2,020 TPM under blue/red at low iron and about 1,050 under green, so roughly twofold rather than ~50% higher; under high iron the direction reverses (about 260 vs. 570). I also noticed a second, highly expressed rhodopsin in the *S. hyperborea* assembly (k123_112997_2), at about twice Sh_PPR's TPM and closely co-expressed across libraries (*r* = 0.99). It has an NDQ motif, typical of sodium-pumping rhodopsins, and a glycine at the G156 position. It might be worth a look, both for the single-PPR framing and because it's the one with an antenna-compatible residue.

## Fig. 2 legend


This one is probably minor, but three high-iron *S. hyperborea* libraries (L_14, L_18, L_20) carry about 8–15% *Pseudo-nitzschia*-assigned TPM. It might be worth checking for index hopping or cross-contamination.

## Data availability


Small fix: PRJNA476717 doesn't resolve at NCBI. Supplemental Table 1V lists PRJNA1476717, which works.

## Sequencing


The SRA records list these runs as single (interleaved) rather than paired-end, in case it's worth aligning the two.

## Light units


I think m⁻² s⁻¹ is meant here.

## PPR labels (Discussion)


Small typo: both rhodopsins in this sentence are labeled Ps_PPR2; I think the first should be Ps_PPR1. There's also a "Ps_PP2" in the Results, in the sentence beginning "Three-dimensional predictions indicated Ps_PP2".

## Closing (can go on the general comment thread)

Thanks again for sharing this work and the data so openly. Even with the culture question, the iron response of these rhodopsins and the broader question of spectral niche are really valuable. I'd be glad to help with any of the reanalysis.
