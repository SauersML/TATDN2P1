# TATDN2P1

**Human `TATDN2P1` (`ENSG00000198414`, HGNC:39254, NCBI Gene `100131103`) is a conserved, testis-expressed protein-coding gene currently misannotated as a processed pseudogene.**

Across human population genetics, ~100-million-year mammalian evolution, normal human testis long-read RNA, ribosome profiling, and three-protease mass spectrometry, `TATDN2P1` satisfies the GENCODE/HAVANA, NCBI RefSeq, and UniProtKB criteria for reclassification from processed pseudogene to `protein_coding` (652 aa; GRCh38 `chrX:44,284,288–44,286,246 +`; CHM13v2.0 `chrX:43,690,601–43,692,559 +`). Biochemical function and knockout phenotypes have not yet been tested experimentally.

## Summary of Evidence

| Evidence | Summary |
|---|---|
| **Locus & ORF** | Single-exon 1,959-nt (652-aa) ORF on GRCh38 `chrX:44,284,288–44,286,246 (+)` opposite `EFHC2` intron 2, with a strong Kozak start at codon 1 (`AAAGAA[ATG]G`, present in 26/27 mammals), an upstream in-frame stop (`-39 nt`), and 0 internal stops across 347/347 HPRC chrX haplotypes. *(Because codons 1–40 have low short-read uniqueness against `TATDN2P3` and the first detected MS peptide starts at aa 48, an alternative start at codon 23—present in 14/27 species—cannot be excluded.)* |
| **Human population constraint** | **0 loss-of-function (LoF) variants** in gnomAD v4.1 genomes where **24.2** are expected under the chrX neutral rate (`p = 3e-11`, 95% upper bound O/E `0.15`; 0 LoFs across gnomAD v4.1 genomes + 61KJPN + TOPMed, ~42 expected), while synonymous variation matches neutral expectation (66 observed vs 63.4 expected) and missense variation is depleted (102 vs 161.5, O/E `0.63`). *(One singleton stop allele appears in poorly covered exomes at codon 499: 1/42,905.)* |
| **Mammalian conservation & PhyloCSF** | Single Boreoeutherian retrotransposition (~95–100 Mya). An intact ≥550-aa ORF is preserved in **172/180 (95.6%)** Boreoeutherian assemblies in the broad genome scan and in **25/29 (86.2%)** species with an unambiguous single-copy ortholog (**13/13** simian primates; ≥90% of 652 codons) vs 1/345 chrX pseudogenes (neutral simulation median 1/29, max 5/29, `p = 1e-4`). Purifying selection acts strongly on the C-terminal TatD nuclease domain (aa 384–652: primate `dN/dS = 0.54`, held-out masked primate branches `0.385 [0.277–0.536]`, non-primate mammals `0.37`; UCSC 58-mammal smoothed PhyloCSF **+2.80**, raw **+6.67**, exceeding 76/76 length-matched chrX pseudogenes), while the disordered N-terminal half (aa 1–383) evolves rapidly (`dN/dS = 1.42` in primates), giving moderate whole-frame `dN/dS` (`0.74` across the 27-species protein-guided `codeml` alignment, `p = 2e-15`; `0.75` in simians; `0.98` across 66 primate genera). All **6 conserved TatD metal-binding residues** (`D388, H390, E484, H521, H546, D598`) are preserved. NCBI automatic annotation is currently mixed across mammals—already `protein_coding` in chimpanzee, bonobo, gorilla, orangutans, siamang (`LOC134736062`), rat (`Tatdn2l1`, Gene `120099196`), and many bats/carnivores/cetaceans, while still `pseudo` in human (`100131103`), mouse (`Gm14514`, Gene `100417276`), macaques, baboon, green monkey, and marmoset. |
| **Normal testis RNA** | Testis-specific transcription (GTEx v10: 0.90 TPM vs ≤0.05 TPM elsewhere) with an ENCODE adult testis RAMPAGE TSS (`chrX:44,283,673–44,283,758`). Normal human testis PacBio Iso-Seq (`PRJNA659632`, `SRR12544673`) spans continuously from upstream of the TSS across the 100% exact, unspliced 1,959-nt ORF into the 3' UTR, with overlapping Iso-Seq (`SRR12544672`) and ENCODE testis ONT reads reaching the canonical `AATAAA` polyA site. |
| **Normal testis translation (Ribo-seq)** | Normal adult human testis Ribo-seq (`PRJEB28810`, 3 donors) yields **554 strict uniquely mapping P-sites** (`192 / 246 / 116` per donor) with strong 3-nt reading-frame periodicity: **423 / 69 / 62** across frames 0/1/2 (**76.4%** in frame 0, `p = 1.8e-23`, 12× higher density than the 3' UTR; 0/356 chrX pseudogenes pass). |
| **Normal testis protein (3-protease MS)** | Independently detected in **all 3 proteases** in normal adult human testis (`PXD009737` / `MSV000086491`, 108 fractions, 1% FDR against the 294k human proteome + 6-frame `TATDN2P3`): Trypsin (`prot_q = 9.2e-5`, 7 peptides), Lys-C (`1.1e-4`, 8 peptides), Glu-C (`1.6e-4`, 4 peptides) — **17 unique ≥9-aa peptides covering 212/652 aa (32.5%)**, spanning both the N-terminal half (from aa 48) and the C-terminal nuclease domain to the exact stop codon (`aa 632–652`). **9 strictly non-overlapping ≥9-aa peptides** carry 2 to 17 non-I/L differences vs parent `TATDN2` unexplained by any gnomAD v4.1 variant. All 18 ≤30-aa spectra match Prosit HCD predictions (cosine **0.827–0.997**, median **0.962**, 10/10 top ions) vs parent `TATDN2` (median **0.454**). Replicated in `PXD010154` (Wang et al. 2019) and `PXD006291` (Zhu et al. 2018, physical synthetic MS2 confirmation for 2 tryptic peptides). Negative controls: **0 hits** in `TATDN2P3` (6 frames), 28 other human tissues, or mature sperm (`PXD002367`). |
| **Prior literature** | Annotated as a processed pseudogene in GENCODE and HGNC; testis RNA noted in Bgee; listed in OpenProt (`IP_559521`); two tryptic peptides reported in Zhu et al. 2018 (*Nat. Commun.* 9:903); mixed protein-coding/pseudogene automatic annotation across mammals in NCBI. |
| **Caveats & open items** | Translation start at codon 23 cannot yet be excluded vs codon 1; the disordered N-terminal half evolves rapidly; no single read spans TSS to poly(A) continuously (overlapping Iso-Seq/ONT reads cover the 3' UTR to `AATAAA`); biochemical function and knockout phenotype are untested; optional same-run heavy-labeled synthetic PRM co-elution for multi-difference peptides would complete strict HUPO-HPP PE1 validation. |

---

## Figures

### 1. Retrocopy origin on the X chromosome
![Origin of TATDN2P1 as a mammalian retrocopy of TATDN2](figures/tatdn2p1_origin.png)

*`TATDN2P1` is a retrocopy of spliced `TATDN2` mRNA from chromosome 3 inserted into intron 2 of `EFHC2` on chromosome X (~95–100 Mya). All 8 parent exons are joined without introns (27,823 bp of intron absent), and the 3' end retains the poly(A) signal and poly(A) tract left by retrotransposition.*

### 2. Two-domain purifying selection
![Purifying selection concentrated on the C-terminal nuclease domain](figures/tatdn2p1_selection.png)

*`dN/dS` for each half of the protein (whiskers: 95% confidence intervals). The C-terminal TatD nuclease domain (aa 384–652) is constrained well below the neutral band in primates (`0.54`), held-out primate branches (`0.385`), and non-primate mammals (`0.37`), whereas the disordered N-terminal half (aa 1–383) evolves rapidly at or above neutrality.*

### 3. Human loss-of-function depletion
![Depletion of loss-of-function variants in gnomAD](figures/tatdn2p1_people.png)

*Observed vs expected loss-of-function (LoF) variants in gnomAD v4.1 genomes across chrX genes (black: protein-coding genes; red: chrX processed pseudogenes; blue: `TATDN2P1` with 95% upper bound). `TATDN2P1` has 0 observed LoF variants (`p = 3e-11` vs 24.2 expected in gnomAD v4.1 genomes), clustering with constrained protein-coding genes rather than neutral pseudogenes.*

### 4. Preservation across mammals
![Open reading frame preserved across Boreoeutherian mammals](figures/tatdn2p1_mammals.png)

*Number of species (out of 29 Boreoeutherian mammals with an unambiguous single-copy ortholog) retaining an intact ≥90% reading frame (`25/29`, including `13/13` simians), compared with 10,000 neutral evolution simulations on the same phylogeny (median `1/29`, maximum `5/29`, `p = 1e-4`). In the broader genome scan, `172/180` (95.6%) Boreoeutherian assemblies retain an intact ≥550-aa ORF.*

### 5. Active translation in normal human testis (Ribo-seq)
![In-frame ribosome footprints in normal human testis](figures/tatdn2p1_ribosomes.png)

*Normal adult human testis ribosome footprints (`PRJEB28810`, 3 donors). Each dot is a gene; the y-axis shows the fraction of strictly unique P-sites in reading frame 0 (0.33 expected by chance). `TATDN2P1` (`76.4%` in frame 0 across 554 P-sites, `p = 1.8e-23`) clusters with canonical protein-coding genes and separates cleanly from chrX pseudogenes (`0/356` pass).*

### 6. Three-protease peptide coverage in normal adult testis
![17 unique peptides across Trypsin, Lys-C, and Glu-C covering 32.5% of TATDN2P1](figures/tatdn2p1_coverage.png)

*Normal human testis peptides (`PXD009737`, 1% FDR) from Trypsin, Lys-C, and Glu-C mapped across the 652-aa protein. Filled boxes: unique to `TATDN2P1` (cannot be explained by parent `TATDN2` or any gnomAD v4.1 variant). Outline boxes: differ from reference `TATDN2` but overlap a rare variant position. Seventeen unique peptides cover 32.5% of the protein up to the C-terminal stop codon; 0 hits appear in 28 other tissues, `TATDN2P3`, or mature sperm.*

### 7. Observed testis MS2 spectra vs Prosit HCD predictions
![Observed normal human testis MS2 spectra vs Prosit HCD predictions across all 3 proteases](figures/tatdn2p1_spectra.png)

*Four normal human testis HCD MS2 spectra (blue, top) mirrored against Prosit-predicted spectra for `TATDN2P1` (black, bottom) across all three proteases. Blue sequence letters mark amino-acid positions where `TATDN2P1` differs from parent `TATDN2`.*

### 8. Spectral discrimination from parent TATDN2
![Spectral match of all 18 detected spectra to TATDN2P1 vs homologous parent TATDN2](figures/tatdn2p1_vsparent.png)

*Cosine similarity of all 18 detected ≤30-aa testis spectra against Prosit predictions for `TATDN2P1` vs the homologous parent `TATDN2` peptide. Horizontal bars mark medians (**0.96** vs **0.45**), confirming that the observed spectra derive from `TATDN2P1` rather than parent-protein misassignment.*

---

## Complete Three-Protease Peptide Table (`PXD009737`)

<details>
<summary>All 17 unique ≥9-aa peptides passing 1% peptide FDR in normal adult human testis (click to expand)</summary>

Rows marked `*` form a 9-peptide strictly non-overlapping set in which every peptide carries 2–17 non-I/L differences from parent `TATDN2` unexplained by any gnomAD v4.1 variant (0 matches in the 294k human proteome under I=L; 0 deamidation/I=L collisions with `TATDN2` or `TATDN2P3`).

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
| `*` | LysC | 516–534 | `KPMMIHCREADEDLLHILK` | 19 | 2.06e-5 | 4 (**3**) | 1 | **0.936** (0.505) |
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
- **Transcriptomics & Translation:** GTEx v10, ENCODE adult testis RAMPAGE and ONT (`ENCLB314AJG` / `SRR39821035`), normal testis PacBio Iso-Seq (`PRJNA659632`: `SRR12544673`, `SRR12544672`), normal testis Ribo-seq (`PRJEB28810`, 3 donors).
- **Constraint & Conservation:** gnomAD v4.1, 61KJPN, TOPMed, HPRC, UCSC 58-mammal PhyloCSF, Zoonomia / RefSeq mammalian assemblies.
- **`figures/`** — All 8 figures shown above.
- **`data/`** — Machine-readable summary tables (3-protease Prosit HCD validation, parent/gnomAD variant exclusion, PhyloCSF controls, long-read summaries, mammalian orthologs, NCBI chrX mammalian orthologs, and testis Ribo-seq summaries).
