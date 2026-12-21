# TATDN2P1

**Human `TATDN2P1` (`ENSG00000198414`, HGNC:39254, NCBI Gene `100131103`) is a conserved, testis-expressed protein-coding gene currently annotated as a processed pseudogene.**

Across human population genetics, ~100-million-year mammalian evolution, normal human testis long-read RNA, ribosome profiling, and three-protease mass spectrometry, this repository compiles evidence supporting curation review for reclassification of `TATDN2P1` from processed pseudogene to `protein_coding` by GENCODE/HAVANA, NCBI RefSeq, and UniProtKB (652 aa; GRCh38 `chrX:44,284,288–44,286,246 +`; CHM13v2.0 `chrX:43,690,601–43,692,559 +`). Proposed transcript coordinates (`annotation/TATDN2P1_proposed.gtf`, `.bed`) and peptide genomic coordinates with PRIDE raw-file and scan identifiers (`data/peptides_pxd009737_genomic.tsv`) are provided for direct review. Biochemical function and knockout phenotypes have not yet been tested experimentally.

## Summary of Evidence

| Evidence | Summary |
|---|---|
| **Locus & ORF** | Single-exon 1,959-nt (652-aa) ORF on GRCh38 `chrX:44,284,288–44,286,246 (+)` opposite `EFHC2` intron 2, with a strong Kozak start at codon 1 (`AAAGAA[ATG]G`, present in 26/27 mammals), an upstream in-frame stop (`-39 nt`), and 0 internal stops across **347/347** HPRC chrX haplotypes (`data/hprc_haplotypes.tsv`). *(Because codons 1–40 have low short-read uniqueness against `TATDN2P3` and the first detected MS peptide starts at aa 48, an alternative start at codon 23—present in 14/27 species—cannot be excluded.)* |
| **Human population constraint** | **0 loss-of-function (LoF) variants** in gnomAD v4.1 genomes where **24.2** are expected under the chrX neutral rate scaled by the ±50 kb local noncoding factor `0.782` (`p = 3.2e-11`, 95% upper bound O/E `0.15`; unscaled chrX expectation `30.9`; 0 LoFs across gnomAD v4.1 genomes + 61KJPN + TOPMed, ~42 expected), while synonymous variation matches neutral expectation (66 observed vs 63.4 expected, O/E `1.04`) and missense variation is depleted (102 vs 161.5, O/E `0.63`; nuclease domain aa 384–652 missense O/E `0.31`, N-terminal half aa 1–383 `0.89`; `data/gnomad_constraint_summary.tsv`). *(One singleton stop allele appears in poorly covered exomes at codon 499: 1/42,905.)* |
| **Mammalian conservation & PhyloCSF** | Single Boreoeutherian retrotransposition (~95–100 Mya). An intact ≥550-aa ORF is preserved in **172/180 (95.6%)** Boreoeutherian assemblies in the broad genome scan (`data/orthologs_mammals_471.tsv`) and in **25/29 (86.2%)** species with an unambiguous single-copy ortholog (**13/13** simian primates; ≥90% of 652 codons; `data/orthologs_29_panel.tsv`) vs 1/345 chrX pseudogenes (neutral simulation median 1/29, max 5/29, `p = 1e-4`). Purifying selection acts strongly on the C-terminal TatD nuclease domain (aa 384–652: primate `dN/dS = 0.54`, independent primate branches `0.385 [0.277–0.536]`, non-primate mammals `0.37`; UCSC 58-mammal smoothed PhyloCSF **+2.80**, raw **+6.67**, power `0.73`, positive while **all 6 powered controls** among 76 length-matched chrX pseudogenes are negative, smoothed `-8.70` to `-3.22`; the remaining 70 controls lack alignment power; `data/phylocsf_v6_matched.json`), while the disordered N-terminal half (aa 1–383) evolves rapidly (`dN/dS = 1.42` in primates; site-model tests consistent with heterogeneous/episodic rate acceleration in mammals, while the human terminal branch itself is uninformative, `p = 0.49`), giving moderate whole-frame `dN/dS` (`0.74` across the 27-species protein-guided `codeml` alignment, `p = 2e-15`; `0.75` in simians; `0.98` across 66 primate genera; `data/dnds_summary.tsv`). All **6 conserved TatD metal-binding residues** (`D388, H390, E484, H521, H546, D598`) are preserved. NCBI automatic annotation is mixed across mammals—currently `protein_coding` in chimpanzee, bonobo, gorilla, orangutans, siamang (`LOC134736062`), and many bats/carnivores/cetaceans, while `pseudo` in human (`100131103`), mouse (`Gm14514`, Gene `100417276`), macaques, baboon, green monkey, and marmoset (`data/ncbi_x_orthologs.tsv`, where discontinued rat Gene `120099196` is flagged). |
| **Normal testis RNA** | Testis-specific transcription (GTEx v10: 0.90 TPM vs ≤0.05 TPM elsewhere) with an ENCODE adult testis RAMPAGE TSS (`chrX:44,283,673–44,283,758`). Normal human testis PacBio Iso-Seq read `SRR12544673.502521` (`PRJNA659632`, `chrX:44,283,579–44,287,025`, 0 gaps) spans continuously from upstream of the TSS across the 100% exact, unspliced 1,959-nt ORF and terminates immediately before a 28-A genomic Alu tract (`44,287,026–44,287,060`, internal oligo-dT priming rather than the true 3' cleavage site). Overlapping unspliced Iso-Seq read `SRR12544672.304632` (`chrX:44,286,964–44,289,176`, 0 gaps) extends across the distal 3' UTR to 13 nt past the canonical `AATAAA` poly(A) signal (`44,289,158`), supported by ENCODE testis ONT fragments (`SRR39821035`). A 341-nt gap (`chrX:44,286,777–44,287,117`, 531 nt downstream of the stop) in one PacBio 3' UTR read (`SRR12544673.231216`) connects two 91.8%-identical tandem Alu direct repeats, is absent from `0/347` HPRC chrX haplotypes and `0` ONT reads, and appears in only `1/400` (`0.25%`) UMIs across 9 adult testis UMI RNA-seq libraries (`399` unspliced left-boundary UMIs vs `1` gap UMI / 2 reads in `SRR6459187`), consistent with rare RT template switching rather than a major NMD splice isoform (`data/longread_v3_summary.json`). |
| **Normal testis translation (Ribo-seq)** | Normal adult human testis Ribo-seq (`PRJEB28810`, 3 donors) yields **554 strict uniquely mapping P-sites** (`192 / 246 / 116` per donor) with strong 3-nt reading-frame periodicity: **423 / 69 / 62** across frames 0/1/2 (**76.4%** in frame 0, `p = 1.8e-23`, 12× higher density than the 3' UTR; 0/356 chrX pseudogenes pass). |
| **Normal testis protein (3-protease MS)** | Independently detected in **all 3 proteases** in normal adult human testis (`PXD009737` / `MSV000086491`, 108 fractions, 1% peptide FDR against the 294k human proteome + 6-frame `TATDN2P3`): Trypsin (`prot_q = 9.2e-5`, 7 peptides), Lys-C (`1.1e-4`, 8 peptides), Glu-C (`1.6e-4`, 4 peptides at `pep_q < 0.01`; a 5th Glu-C peptide `GRPKTQNTLICE` in `data/prosit_pxd009737_gluc.json` passes 1% spectrum FDR at `spec_q = 8.9e-3` and Prosit cosine `0.991` but has `pep_q = 0.0256`, so it is excluded from the primary count) — **17 unique ≥9-aa peptides covering 212/652 aa (32.5%)**, spanning both the N-terminal half (from aa 48) and the C-terminal nuclease domain to the exact stop codon (`aa 632–652`). **9 strictly non-overlapping ≥9-aa peptides** carry 2 to 17 non-I/L differences vs parent `TATDN2` unexplained by any gnomAD v4.1 variant. All 18 ≤30-aa primary spectra match Prosit HCD predictions (cosine **0.827–0.997**, median **0.962**, 10/10 top ions) vs parent `TATDN2` (median **0.454**). Full genomic coordinates, PRIDE `.raw`/`.mzML` filenames, and scan numbers are in `data/peptides_pxd009737_genomic.tsv`. Replicated in `PXD010154` (Wang et al. 2019) and `PXD006291` (Zhu et al. 2018, physical synthetic MS2 confirmation for 2 tryptic peptides). Negative controls: **0 hits** in `TATDN2P3` (6 frames), 28 other human tissues, or mature sperm (`PXD002367`). |
| **Prior literature** | Annotated as a processed pseudogene in GENCODE and HGNC; testis RNA noted in Bgee; listed in OpenProt (`IP_559521`); two tryptic peptides reported in Zhu et al. 2018 (*Nat. Commun.* 9:903); mixed protein-coding/pseudogene automatic annotation across mammals in NCBI. |
| **Caveats & open items** | Translation start at codon 1 is supported by an N-terminally acetylated codon-2 peptide and chrX-specific start reads (Fig. 9), with no peptide support for codon 23; the disordered N-terminal half evolves rapidly; no single read spans TSS to poly(A) continuously (`SRR12544673.502521` is internally oligo-dT primed at an Alu A-tail at `44,287,025`, while overlapping unspliced `SRR12544672.304632` reaches `AATAAA` at `44,289,158`); a rare (`0.25%` UMI) 341-nt Alu–Alu gap appears in `SRR12544673.231216`; biochemical function and knockout phenotype are untested; optional same-run heavy-labeled synthetic PRM co-elution for multi-difference peptides would complete strict HUPO-HPP PE1 validation. |

---

## Figures

### 1. Retrocopy origin on the X chromosome
![Origin of TATDN2P1 as a mammalian retrocopy of TATDN2](figures/tatdn2p1_origin.png)

*Spliced `TATDN2` mRNA (chr3) retrotransposed into `EFHC2` intron 2 on chrX: 8 exons joined, poly(A) tract kept.*

### 2. Two-domain purifying selection
![Purifying selection concentrated on the C-terminal nuclease domain](figures/tatdn2p1_selection.png)

*`dN/dS` per half (95% CI): nuclease domain constrained (`0.37`–`0.54`), N-terminal half near neutral.*

### 3. Human loss-of-function depletion
![Depletion of loss-of-function variants in gnomAD](figures/tatdn2p1_people.png)

*gnomAD v4.1 loss-of-function variants, observed vs expected on chrX: `TATDN2P1` has 0 of 24.2 (`p = 3.2e-11`, after ±50 kb local factor `0.782`; unscaled `30.9`; controls unscaled; reproduced by `code/plot_figure3_people.py`).*

### 4. Preservation across mammals
![Open reading frame preserved across Boreoeutherian mammals](figures/tatdn2p1_mammals.png)

*Intact frame in `25/29` mammals vs 10,000 neutral simulations (max `5/29`, `p = 1e-4`).*

### 5. Active translation in normal human testis (Ribo-seq)
![In-frame ribosome footprints in normal human testis](figures/tatdn2p1_ribosomes.png)

*Testis ribosome footprints: `76.4%` of 554 P-sites in frame 0 (`p = 1.8e-23`); chrX pseudogenes `0/356`.*

### 6. Three-protease peptide coverage in normal adult testis
![17 unique peptides across Trypsin, Lys-C, and Glu-C covering 32.5% of TATDN2P1](figures/tatdn2p1_coverage.png)

*17 testis peptides unique to `TATDN2P1` cover 32.5% of the protein; none in 28 other tissues.*

### 7. Observed testis MS2 spectra vs Prosit HCD predictions
![Observed normal human testis MS2 spectra vs Prosit HCD predictions across all 3 proteases](figures/tatdn2p1_spectra.png)

*Four testis spectra (top) mirrored against Prosit predictions for `TATDN2P1` (bottom).*

### 8. Spectral discrimination from parent TATDN2
![Spectral match of all 18 detected spectra to TATDN2P1 vs homologous parent TATDN2](figures/tatdn2p1_vsparent.png)

*18 primary spectra match `TATDN2P1` (median cosine **0.96**), not parent `TATDN2` (**0.45**).*

### 9. Translation start: codon 1, and the start reads come from chrX
![Adult testis reads over codons 1-46 that distinguish chrX TATDN2P1 from chr13 TATDN2P3](figures/tatdn2p1_start_chrX_vs_chr13.png)

*An N-terminally acetylated peptide beginning at codon 2 (`Ac-ASLEEGIYSLK`, initiator Met removed; `PXD009737` Trypsin12 scan 45740, peptide `q = 2.4e-5`) marks codon 1 as the start; codon 23 has no N-terminal peptide in any of 10 searches (`data/nterm_proteomics_audit.json`). Codons 1-46 are shared with the chr13 copy `TATDN2P3`, whose frame stops at codon 47. Adult testis reads that can only come from one copy come from chrX: Ribo-seq 16 vs 0, ENCODE RNA-seq 1/34/60 vs 0/0/4 (`data/tatdn2p3_chr13_rna_riboseq_audit.tsv`; `code/plot_figure9_start_chrX_vs_chr13.py`).*

---

## Complete Three-Protease Peptide Table (`PXD009737`)

<details>
<summary>All 17 unique ≥9-aa peptides passing 1% peptide FDR in normal adult human testis (click to expand)</summary>

Rows marked `*` form a 9-peptide strictly non-overlapping set in which every peptide carries 2–17 non-I/L differences from parent `TATDN2` unexplained by any gnomAD v4.1 variant (0 matches in the 294k human proteome under I=L; 0 deamidation/I=L collisions with `TATDN2` or `TATDN2P3`). Genomic coordinates, original PRIDE `.raw`/`.mzML` filenames, and scan numbers for all rows (plus the 5th supporting Glu-C peptide `GRPKTQNTLICE` at `spec_q = 8.9e-3`, `pep_q = 0.0256`) are provided in `data/peptides_pxd009737_genomic.tsv`.

| Non-overlapping | Protease | aa | Peptide Sequence | Len | `pep_q` | Non-I/L diffs vs TATDN2 (gnomAD-unexpl) | P3 diffs | Prosit HCD cos (parent ctrl) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `*` | Trypsin / Lys-C | 48–72 | `GRPQDSGSSLSLSVLQEILGDDIPK` | 25 | 1.29e-5 / 2.06e-5 | 13 (**12**) | 14 | **0.921 / 0.958** (0.621 / 0.423) |
| | Glu-C | 65–75 | `ILGDDIPKVKE` | 11 | 1.26e-3 | 7 (**7**) | 2 | **0.958** (0.168) |
| `*` | Glu-C | 145–175 | `KCSQPSNFLDDYNPHVIIQKRLSNQSRVICE` | 31 | 5.14e-5 | 19 (**17**) | 9 | >30 aa (11b/15y, 3 scans) |
| | Lys-C | 165–176 | `RLSNQSRVICEK` | 12 | 3.26e-5 | 8 (**6**) | 3 | **0.976** (0.718) |
| `*` | Lys-C | 267–284 | `SSCYPSLGSSSNTLQAGK` | 18 | 2.06e-5 | 6 (**3**) | 2 | **0.992** (0.142) |
| `*` | Glu-C | 322–332 | `NTSRDLKMTEE` | 11 | 2.42e-3 | 4 (**4**) | 1 | **0.993** (0.485) |
| `*` | Lys-C | 337–352 | `NSSLFYYSRNVEAEAK` | 16 | 2.06e-5 | 8 (**7**) | 2 | **0.966** (0.050) |
| `*` | Trypsin | 356–369 | `VYQEETLGHPYGGR` | 14 | 1.29e-5 | 8 (**4**) | — | **0.827** (0.005) |
| | Trypsin / Lys-C | 479–492 | `AVAFGEMGLDYSSK` | 14 | 4.52e-5 / 2.06e-5 | 1 (0) | 3 | **0.946 / 0.996** (0.745 / 0.724) |
| `*` | Lys-C | 516–534 | `KPMMIHCREADEDLLHILK` | 19 | 2.06e-5 | 4 (**3**) | 1 | **0.936** (0.505) |
| | Trypsin | 524–534 | `EADEDLLHILK` | 11 | 1.29e-5 | 2 (**1**) | — | **0.949** (0.308) |
| | Trypsin | 593–605 | `IIVETDAPFFLPR` | 13 | 1.29e-5 | 1 (0) | — | **0.997** (0.622) |
| `*` | Glu-C | 597–626 | `TDAPFFLPRWVPKSYCQYAHPGLALHTVRE` | 30 | 8.21e-5 | 3 (**2**) | 5 | **0.925** (0.912) |
| | Lys-C | 610–631 | `SYCQYAHPGLALHTVREIARIK` | 22 | 2.17e-4 | 2 (**2**) | 1 | **0.969** (0.237) |
| | Trypsin | 610–625 | `SYCQYAHPGLALHTVR` | 16 | 1.29e-5 | 1 (**1**) | — | **0.987** (0.972) |
| | Lys-C | 632–652 | `GVSLSHTLTVLRENTHRLYHL` *(C-term)* | 21 | 2.06e-5 | 8 (**7**) | 8 | **0.914** (0.057) |
| `*` | Trypsin | 632–643 | `GVSLSHTLTVLR` | 12 | 1.29e-5 | 6 (**5**) | — | **0.985** (0.068) |

</details>

## Public Data Accessions & Repository Layout

- **Proteomics:** `PXD009737` / `MSV000086491` (normal human testis, 3 proteases), `PXD010154` (Wang et al. 2019), `PXD006291` (Zhu et al. 2018), `PXD002367` / `MSV000082508` (mature sperm negative control).
- **Transcriptomics & Translation:** GTEx v10, ENCODE adult testis RAMPAGE and ONT (`ENCLB314AJG` / `SRR39821035`), normal testis PacBio Iso-Seq (`PRJNA659632`: `SRR12544673`, `SRR12544672`), normal testis UMI RNA-seq (`PRJNA429584`: `SRR6459187`–`SRR7553901`), normal testis Ribo-seq (`PRJEB28810`, 3 donors).
- **Constraint & Conservation:** gnomAD v4.1, 61KJPN, TOPMed, HPRC, UCSC 58-mammal PhyloCSF, Zoonomia / RefSeq mammalian assemblies.
- **`annotation/`** — Annotator-ready GRCh38 gene models (`TATDN2P1_proposed.gtf`, `TATDN2P1_proposed.bed`).
- **`blind-check/`** — Pre-registered independent verification plan (`PLAN.md`, `PLAN.sha256`) and blinded outcome (`RESULT.md`).
- **`code/`** — Reproducibility scripts (`gnomad_constraint.py`, `hprc_haplotypes.py`, `plot_figure3_people.py`, `plot_figure9_start_chrX_vs_chr13.py`).
- **`figures/`** — All 9 figures shown above.
- **`data/`** — Machine-readable backing tables: gnomAD constraint (`gnomad_constraint_summary.tsv`, `gnomad_chrx_controls.tsv`, `gnomad_coding_variants.json`), HPRC haplotypes (`hprc_haplotypes.tsv`), mammalian orthologs & `dN/dS` (`orthologs_29_panel.tsv`, `orthologs_mammals_471.tsv`, `mammalian_orthologs.json`, `ncbi_x_orthologs.tsv`, `dnds_summary.tsv`), PhyloCSF (`phylocsf_v6_matched.json`), long-read & 341-nt Alu forensics (`longread_v3_summary.json`), Ribo-seq (`testis_riboseq_summary.txt`), and 3-protease MS/Prosit tables (`peptides_pxd009737_genomic.tsv`, `prosit_pxd009737_{trypsin,lysc,gluc}.json`, `parent_variant_audit.json`, `msv82508_sperm_v4_summary.json`, `tatdn2p1_protein.fa`).
