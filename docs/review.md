# Review notes: Zepernick et al., "Spectral tuning of proton-pumping rhodopsins underscores distinct light adaptations in polar diatoms"

bioRxiv, doi [10.64898/2026.11.24.768933](https://doi.org/10.64898/2026.11.24.768933), v1 posted 26 November 2026.

These are reviewer-style notes. For the collegial versions posted as inline comments, see [biorxiv_comments.md](biorxiv_comments.md). Every number below is produced by a script in [`scripts/`](../scripts); the [README](../README.md) maps numbers to scripts. Drafted with Claude Opus 5.5 (Claude Science) under the direction of Cameron MacQuarrie; see [AI use](../README.md#ai-use).

## Summary of the preprint

The authors grew two Southern Ocean diatoms, *Pseudo-nitzschia subcurvata* (UNC1901) and *Synedra hyperborea* (UNC1904), under green (530 nm) or blue plus red (440 and 660 nm) light at high or low iron, with three cultures per treatment. They report that *P. subcurvata* uses two proton-pumping rhodopsins (PPRs), one expressed under green light (Ps_PPR1) and a newly described one expressed under blue/red light (Ps_PPR2), while *S. hyperborea* expresses one PPR under both. They propose that the PPRs are xanthorhodopsins and that diadinoxanthin acts as a blue-light antenna.

## Main concern: the *P. subcurvata* blue/red cultures look like a different diatom

- **Gene switching.** In *P. subcurvata*, about 3,800 genes are expressed (TPM ≥10) in all six blue/red libraries and essentially absent (TPM ≤1) in all six green libraries, and about 2,800 show the reverse. The same test by iron gives zero, and *S. hyperborea* gives zero for light and for iron. Switched genes include chloroplast-encoded *psbA* (main contig about 546 TPM under blue/red, 1.5 under green).
- **18S reads in the raw SRA data.** In green libraries, most 18S reads match *P. subcurvata* at ≥97% identity, and the consensus is 99.7% identical to the authors' UNC1901 18S (OM993293). In blue/red libraries, about 2% match *P. subcurvata* and most match the *Nitzschia* clade; the consensus is 99.2–99.8% identical to *Nitzschia* species.
- **Plastid.** The main blue/red plastid contig (15.5 kb) best matches *Nitzschia* plastid genomes (about 85–87% identity).
- **Gene taxonomy.** By the supplement's EUKulele labels, blue/red libraries are about 1–2% *Pseudo-nitzschia* compared with about 45–55% in green libraries.

Correction to an earlier draft of these notes: many blue/red genes carry dinoflagellate labels (mostly *Kryptoperidinium*), and an earlier draft described the blue/red cultures as about half dinoflagellate. The 18S data do not support that: dinoflagellate 18S is about 2% of 18S-like reads in both blue/red and green libraries. The likely explanation is that reference transcriptomes of dinoflagellates that carry a *Nitzschia*-like diatom endosymbiont contain that diatom's genes under a dinoflagellate name. The 18S evidence points to a *Nitzschia*-clade diatom.

**Consequences.** Light treatment is confounded with organism identity in *P. subcurvata*. The specialist interpretation, the ~51% of genes differentially expressed by light, the pigment differences and the VDE/ZEP3 co-expression may all reflect two organisms rather than one organism's light response. Ps_PPR2 (about 836 TPM in libraries where *P. subcurvata* is about 2% of 18S reads) is probably not a *P. subcurvata* gene. Its nucleotide sequence is about 92% identical to *Pseudo-nitzschia* rhodopsins in GenBank, consistent with a rhodopsin from a related diatom in the Bacillariaceae; this is an inference, not a demonstration.

## Other concerns

- **Light color is confounded with absorbed light.** Treatments were matched for photon flux, but chlorophyll absorbs 440 nm and 660 nm far better than 530 nm, so green cultures had less usable light. Higher diadinoxanthin (DD) and diatoxanthin (DT) under blue/red fits the standard response to more absorbed light.
- **Transcript level is not spectral tuning.** No absorption spectra, action spectra or pumping measurements are shown. A diatom xanthorhodopsin characterized directly (FcR1, Strauss et al. 2023) is activated by green light.
- **The antenna argument conflicts with the sequences.** All three PPRs carry tryptophan at the *S. ruber* xanthorhodopsin G156 position, where a bulky residue blocks carotenoid binding in characterized xanthorhodopsins. A predicted fenestration in AlphaFold 3 models does not outweigh this.
- **DD and DT statistics.** In Supplemental Table 1C, low-iron blue/red vs. green comparisons for *P. subcurvata* give *p* = 0.116 (DD) and *p* = 0.106 (DT); the *S. hyperborea* DT comparison under high iron gives *p* = 0.455.
- **A second *S. hyperborea* rhodopsin.** k123_112997_2 is expressed at about twice Sh_PPR's level and co-varies with it (*r* = 0.99 on log TPM across 12 libraries). It has an NDQ motif typical of sodium-pumping rhodopsins and glycine at the G156 position. The preprint does not mention it.
- **Statistics reported in the text vs. the supplement.** *P. subcurvata* growth has an iron main effect at *p* = 0.007 (71% of variance) in Table 1A, while the text reports no iron effect (*p* > 0.273). For *P. subcurvata* chlorophyll a per carbon, Table 1A gives light *p* = 0.002 and iron *p* = 0.054. Per-replicate values are not in the supplement.
- **Sh_PPR fold change.** About 1.9× higher under blue/red than green at low iron (the text says about 50%), and about 0.45× at high iron.

## What holds up

- Ps_PPR1 is about 3.1× higher at low vs. high iron under green light, and Sh_PPR is induced by low iron, consistent with earlier work (Marchetti et al. 2012, 2015; Andrew et al. 2023).
- Ps_PPR1 and Ps_PPR2 differ at 31 of 260 aligned residues (88.1% identity), as stated. All three PPRs have leucine at the proteorhodopsin 105 position and the DTE proton-pump motif.
- The ~3× (Ps_PPR1) and ~7× (Ps_PPR2) iron responses reproduce from Table 1E.

## Minor

- BioProject PRJNA476717 in the text does not resolve; Table 1V lists PRJNA1476717, which does.
- Methods say paired-end; SRA lists runs as single (interleaved).
- Light units are written m⁻¹ s⁻² in the methods.
- Both PPRs are labeled Ps_PPR2 in the first Discussion paragraph; "Ps_PP2" appears in the Results.
- Three high-iron *S. hyperborea* libraries (L_14, L_18, L_20) carry about 8–15% *Pseudo-nitzschia*-assigned TPM.

## Suggested experiments

1. Check what is in each culture: 18S or *rbcL* PCR and microscopy, and repeat with a verified clonal *P. subcurvata*.
2. Measure the pumps directly: heterologous expression, absorption and action spectra, proton pumping.
3. Match light treatments for absorbed photons, or run light curves.
4. Test the antenna: reconstitution with DD or DT, and a W-to-G mutant.

## References

- Andrew et al. 2023. Widespread use of proton-pumping rhodopsin in Antarctic phytoplankton. PNAS. https://doi.org/10.1073/pnas.2307638120
- Balashov et al. 2005. Xanthorhodopsin: a proton pump with a light-harvesting carotenoid antenna. Science. https://doi.org/10.1126/science.1118046
- Chazan et al. 2023. Phototrophy by antenna-containing rhodopsin pumps in aquatic environments. Nature. https://doi.org/10.1038/s41586-023-05774-6
- Man et al. 2003. Diversification and spectral tuning in marine proteorhodopsins. EMBO J. https://doi.org/10.1093/emboj/cdg183
- Marchetti et al. 2012. Comparative metatranscriptomics identifies molecular bases for the physiological responses of phytoplankton to varying iron availability. PNAS. https://doi.org/10.1073/pnas.1118408109
- Marchetti et al. 2015. Marine diatom proteorhodopsins and their potential role in coping with low iron availability. ISME J. https://doi.org/10.1038/ismej.2015.74
- Strauss et al. 2023. Plastid-localized xanthorhodopsin increases diatom biomass and ecosystem productivity in iron-limited surface oceans. Nat Microbiol. https://doi.org/10.1038/s41564-023-01498-5
