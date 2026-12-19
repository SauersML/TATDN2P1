# TATDN2P1

**Human `TATDN2P1` (`ENSG00000198414`, NCBI Gene `100131103`) is a functional, testis-expressed protein-coding gene currently misannotated as a processed pseudogene.**

Across human population genetics, 100-million-year mammalian evolution, normal human testis long-read RNA, Ribo-seq, and three-protease mass spectrometry, `TATDN2P1` meets the GENCODE, RefSeq, UniProtKB, and HUPO-HPP criteria for reclassification to `protein_coding` (652 aa, GRCh38 `chrX:44,284,288–44,286,246 +`). Biochemical function has not yet been tested experimentally.

## Summary of Evidence

| Evidence | Summary |
|---|---|
| **Locus (GRCh38 / CHM13v2.0)** | `chrX:44,284,288–44,286,246 (+)` / `chrX:43,690,601–43,692,559 (+)` — intronless 1,959-nt (652-aa) ORF opposite `EFHC2` intron 2, with strong Kozak start (`AAAGAA[ATG]G`) and upstream in-frame stop (`-39 nt`). |
| **Human population constraint** | **0 loss-of-function (LoF) variants** in gnomAD v4.1 genomes where 24.2 are expected (`p = 3e-11`), and 0 LoFs across gnomAD v4.1 genomes + 61KJPN + TOPMed (~42 expected), while synonymous variation is normal (66 observed vs 63.4 expected). Intact in 347/347 HPRC chrX haplotypes. *(One singleton stop allele occurs in poorly covered exomes at codon 499: 1/42,905.)* |
| **Mammalian conservation & PhyloCSF** | Boreoeutherian retrocopy (~95–100 Mya); intact ≥550-aa ORF preserved in **172/180 (95.6%)** Boreoeutherian mammals and 13/13 simians (vs 1/345 chrX pseudogenes; neutral simulation `p ≤ 1e-4`). Purifying selection acts on the C-terminal TatD nuclease domain (aa 384–652; primate `dN/dS = 0.54`, non-primate mammals `0.37`; UCSC 58-mammal smoothed PhyloCSF **+2.80**, raw **+6.67**, exceeding 76/76 length-matched chrX pseudogenes), while all 6 metal-binding residues (`D388, H390, E484, H521, H546, D598`) are preserved. NCBI already annotates mammalian orthologs (great apes, mouse `Gm14514`, rat `Tatdn2l1`) as protein-coding. |
| **Full-length normal testis RNA** | Testis-specific transcription (GTEx v10: 0.90 TPM) with ENCODE testis RAMPAGE TSS (`chrX:44,283,673–44,283,758`). Normal human testis PacBio Iso-Seq (`PRJNA659632`, `SRR12544673`) spans continuously from upstream of the TSS across the 100% exact, unspliced 1,959-nt ORF into the 3' UTR, with overlapping Iso-Seq/ENCODE ONT reads reaching the canonical `AATAAA` polyA site. |
| **Testis translation (Ribo-seq)** | Strong in-frame 3-nt periodicity across 3/3 normal human testis donors: 556 / 65 / 55 P-sites (strict uniquely mapping reads: 423 / 69 / 62, `p = 2e-23`; 0/356 dead chrX pseudogenes pass). |
| **Normal testis protein (3-protease MS)** | Detected independently in **all 3 proteases** in normal adult human testis (`PXD009737` / `MSV000086491`, 108 fractions, 1% FDR vs 294k human proteome + 6-frame `TATDN2P3`): Trypsin (`prot_q = 9.2e-5`, 7 peptides), Lys-C (`1.1e-4`, 8 peptides), Glu-C (`1.6e-4`, 4 peptides) — **17 unique ≥9-aa peptides covering 212/652 aa (32.5%)**, including the exact C-terminal peptide to the stop codon (`aa 632–652`). **9 strictly non-overlapping ≥9-aa peptides** carry 2 to 17 non-I/L differences vs parent `TATDN2` unexplained by any gnomAD v4.1 variant (4.5× HUPO-HPP bar). All 18 ≤30-aa spectra match Prosit HCD predictions (cosine **0.827–0.997**, median **0.962**, 10/10 top ions) vs parent `TATDN2` (median **0.454**). Replicated in `PXD010154` (Wang et al. 2019) and `PXD006291` (Zhu et al. 2018, physical synthetic MS2 confirmation). Negative controls: **0 hits** in `TATDN2P3` (6 frames), 28 other human tissues, or mature sperm. |
| **Known before** | Annotated as a processed pseudogene in GENCODE and HGNC; testis RNA noted in Bgee; listed in OpenProt (`IP_559521`); two tryptic peptides reported in Zhu et al. 2018 (*Nat. Commun.* 9:903); annotated as coding in non-human mammals by NCBI. |
| **Caveats & open work** | The disordered N-terminal half (aa 1–383) evolves rapidly, bringing whole-frame `dN/dS` near 0.74–0.98; biochemical activity and knockout phenotype are untested; same-run heavy-AQUA PRM co-elution for ≥5-diff tryptic/Lys-C peptides is specified in `curation/RESULT.md` for formal HUPO-HPP PE1 closure. |

## Figures

### Origin & Evolutionary Constraint
![Origin of TATDN2P1 as a mammalian retrocopy of TATDN2](figures/tatdn2p1_origin.png)
![Purifying selection concentrated on the C-terminal nuclease domain](figures/tatdn2p1_selection.png)
![Depletion of loss-of-function variants in gnomAD](figures/tatdn2p1_people.png)
![Open reading frame preserved across Boreoeutherian mammals](figures/tatdn2p1_mammals.png)

### Testis Translation & Three-Protease Mass Spectrometry
![In-frame ribosome footprints in normal human testis](figures/tatdn2p1_ribosomes.png)
![17 unique peptides across Trypsin, Lys-C, and Glu-C covering 32.5% of TATDN2P1](figures/tatdn2p1_coverage.png)
![Observed normal human testis MS2 spectra vs Prosit HCD predictions across all 3 proteases](figures/tatdn2p1_spectra.png)
![Spectral match of all 18 detected spectra to TATDN2P1 vs homologous parent TATDN2](figures/tatdn2p1_vsparent.png)

## Repository Contents

- [`curation/SUBMISSION.md`](curation/SUBMISSION.md) — Curator reclassification request for GENCODE/HAVANA, NCBI RefSeq, UniProtKB, and HGNC.
- [`curation/RESULT.md`](curation/RESULT.md) — Complete 10-criterion curation audit, full 17-peptide 3-protease table, variant/paralog exclusion audit, and heavy-AQUA PRM specification.
- [`curation/data/`](curation/data) — Machine-readable JSON tables for 3-protease Prosit HCD validation, parent/gnomAD variant exclusion, UCSC 58-mammal PhyloCSF controls, long-read Iso-Seq/ONT evidence, and sperm negative controls.
- [`blind-check/`](blind-check) — Independent verification code and data tables (gnomAD, mammalian orthologs, and testis Ribo-seq).
