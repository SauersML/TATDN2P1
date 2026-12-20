# TATDN2P1

**Human `TATDN2P1` (`ENSG00000198414`, HGNC:39254, NCBI Gene `100131103`) is a conserved, testis-expressed protein-coding gene currently misannotated as a processed pseudogene.**

Across human population genetics, ~100-million-year mammalian evolution (strong purifying selection on the C-terminal TatD nuclease domain paired with recurrent positive selection on the disordered N-terminal tail), adult human testis single-cell and long-read RNA, ribosome profiling, three-protease mass spectrometry, and biobank PheWAS, `TATDN2P1` satisfies the GENCODE/HAVANA, NCBI RefSeq, and UniProtKB criteria for reclassification from processed pseudogene to `protein_coding` (652 aa; GRCh38 `chrX:44,284,288–44,286,246 +`; CHM13v2.0 `chrX:43,690,601–43,692,559 +`). Biochemical function and knockout phenotypes have not yet been tested experimentally.

## Summary of Evidence

| Evidence | Summary |
|---|---|
| **Locus & ORF** | Single-exon 1,959-nt (652-aa) ORF on GRCh38 `chrX:44,284,288–44,286,246 (+)` opposite `EFHC2` intron 2, with a strong Kozak start at codon 1 (`AAAGAA[ATG]G`, present in 26/27 mammals), an upstream in-frame stop (`-39 nt`), and 0 internal stops across 347/347 HPRC chrX haplotypes. *(Because codons 1–40 have low short-read uniqueness against `TATDN2P3` and the first detected MS peptide starts at aa 48, an alternative start at codon 23—present in 14/27 species—cannot be excluded.)* |
| **Human population constraint** | **0 loss-of-function (LoF) variants** in gnomAD v4.1 genomes where **24.2** are expected under the chrX neutral rate (`p = 3e-11`, 95% upper bound O/E `0.15`; 0 LoFs across gnomAD v4.1 genomes + 61KJPN + TOPMed, ~42 expected), while synonymous variation matches neutral expectation (66 observed vs 63.4 expected) and missense variation is depleted (102 vs 161.5, O/E `0.63`). Across combined gnomAD v4.1 genomes + exomes, coding variation splits sharply by domain: **88 missense / 40 silent** in the N-terminal half (including all 5 common variants, AF `0.9–15.1%`) vs **23 missense / 27 silent** in the C-terminal nuclease (**0/6** metal-binding active-site residues hit). *(One singleton stop allele appears in poorly covered exomes at codon 499: 1/42,905.)* |
| **Mammalian conservation & PhyloCSF** | Single Boreoeutherian retrotransposition (~95–100 Mya). An intact ≥550-aa ORF is preserved in **172/180 (95.6%)** Boreoeutherian assemblies in the broad genome scan and in **25/29 (86.2%)** species with an unambiguous single-copy ortholog (**13/13** simian primates; ≥90% of 652 codons) vs 1/345 chrX pseudogenes (neutral simulation median 1/29, max 5/29, `p = 1e-4`). Purifying selection acts strongly on the C-terminal TatD nuclease domain (aa 384–652: primate `dN/dS = 0.54`, independent primate branches `0.385 [0.277–0.536]`, non-primate mammals `0.37`; UCSC 58-mammal smoothed PhyloCSF **+2.80**, raw **+6.67**, exceeding 76/76 length-matched chrX pseudogenes), while the disordered N-terminal half (aa 1–383) is under recurrent positive selection (`dN/dS = 1.42` in primates), giving moderate whole-frame `dN/dS` (`0.74` across the 27-species protein-guided `codeml` alignment, `p = 2e-15`; `0.75` in simians; `0.98` across 66 primate genera). All **6 conserved TatD metal-binding residues** (`D388, H390, E484, H521, H546, D598`) are preserved. NCBI automatic annotation is currently mixed across mammals—already `protein_coding` in chimpanzee, bonobo, gorilla, orangutans, siamang (`LOC134736062`), rat (`Tatdn2l1`, Gene `120099196`), and many bats/carnivores/cetaceans, while still `pseudo` in human (`100131103`), mouse (`Gm14514`, Gene `100417276`), macaques, baboon, green monkey, and marmoset. |
| **Recurrent N-terminal positive selection** | Formal `codeml` codon tests (free branch lengths, zero-gap `cleandata=1`) prove ongoing positive selection strictly in the disordered N-terminal half (aa 1–383): 27-mammal N-term `M0 ω = 1.24 (p = 1.1e-3)`, **`M2a vs M1a 2ΔL = 43.1 (p = 4.5e-10)`**, **`M8 vs M8a 2ΔL = 36.7 (p = 6.9e-10)`** (354-codon occ50 `p = 7.9e-27 / 3.0e-15`), with 60-codon windows peaking at **aa 181–240 (`ω = 1.53, p = 3.2e-4`)** and **aa 331–390 (`ω = 1.36, p = 0.014`)**. Replicates independently in **Primates** (16 spp, `p = 5.7e-7 / 4.1e-8`), **Non-primates** (11 spp nogap, `p = 1.5e-8 / 1.0e-9`), and **Laurasiatheria** (8 spp nogap, `p = 4.2e-10 / 1.9e-5`); Branch-Site A is positive in **Laurasiatheria (`p = 2.5e-10`)**, **Simians (`p = 1.0e-4`)**, and **Glires (`p = 0.019`)**, and null on the Human branch alone (`p = 1.00`). Controls pass: C-term nuclease (`2ΔL = 0, p = 1.00`) and 27-mammal parent **`TATDN2`** (`ω = 0.03–0.46`, `M2a p = 1.00`) are strictly purifying; MNM/CpG controls across 6 disjoint simian sister pairs give pure 1-nt `dN/dS = 1.75 (p = 8.2e-3)` and non-CpG 1-nt `1.77 (p = 1.7e-2)`; N-term GC3 (`48.1%`) < C-term (`57.0%`), ruling out gBGC. |
| **Normal testis RNA** | Testis-specific transcription (GTEx v10: 0.90 TPM vs ≤0.05 TPM elsewhere) with an ENCODE adult testis RAMPAGE TSS (`chrX:44,283,673–44,283,758`). Normal human testis PacBio Iso-Seq (`PRJNA659632`, `SRR12544673`) spans continuously from upstream of the TSS across the 100% exact, unspliced 1,959-nt ORF into the 3' UTR, with overlapping Iso-Seq (`SRR12544672`) and ENCODE testis ONT reads reaching the canonical `AATAAA` polyA site. In adult human testis single-cell RNA-seq (`GSE109037`, 9 runs; paralog-disambiguated with `0/6,500` simulated `TATDN2P3`/`TATDN2P2`/`TATDN2` reads misassigned), `TATDN2P1` is expressed in early male germ cells (**17.9–20.5** molecules/M in spermatogonia, **12.3** in early spermatocytes) and drops **~35-fold** in late spermatocytes (**0.35**) and round spermatids (**0.34**), holding in all 6 runs with both stages. |
| **Normal testis translation (Ribo-seq)** | Normal adult human testis Ribo-seq (`PRJEB28810`, 3 donors) yields **554 strict uniquely mapping P-sites** (`192 / 246 / 116` per donor) with strong 3-nt reading-frame periodicity: **423 / 69 / 62** across frames 0/1/2 (**76.4%** in frame 0, `p = 1.8e-23`, 12× higher density than the 3' UTR; 0/356 chrX pseudogenes pass). |
| **Normal testis protein (3-protease MS)** | Independently detected in **all 3 proteases** in normal adult human testis (`PXD009737` / `MSV000086491`, 108 fractions, 1% FDR against the 294k human proteome + 6-frame `TATDN2P3`): Trypsin (`prot_q = 9.2e-5`, 7 peptides), Lys-C (`1.1e-4`, 8 peptides), Glu-C (`1.6e-4`, 4 peptides) — **17 unique ≥9-aa peptides covering 212/652 aa (32.5%)**, spanning both the N-terminal half (from aa 48) and the C-terminal nuclease domain to the exact stop codon (`aa 632–652`). **9 strictly non-overlapping ≥9-aa peptides** carry 2 to 17 non-I/L differences vs parent `TATDN2` unexplained by any gnomAD v4.1 variant. All 18 ≤30-aa spectra match Prosit HCD predictions (cosine **0.827–0.997**, median **0.962**, 10/10 top ions) vs parent `TATDN2` (median **0.454**). Replicated in `PXD010154` (Wang et al. 2019) and `PXD006291` (Zhu et al. 2018, physical synthetic MS2 confirmation for 2 tryptic peptides). Negative controls: **0 hits** in `TATDN2P3` (6 frames), 28 other human tissues, or mature sperm (`PXD002367`). |
| **Human biobank PheWAS** | Clean negative across all 5 common N-terminal coding variants (`H196R`, `T137K`, `V318A`, `L166I`, `P184L`) and `33` locus variants (`±10 kb`) in **FinnGen R12** (`2,470` traits) and **UKB-TOPMed** (`1,419` traits): **0 hits** reach locus-wide significance (`p = 3.9e-7`). The nearby `EFHC2` glaucoma peak (`200 kb` away, `p ~ 1e-12`) is unlinked (`r² ≤ 0.03`), fitting a spermatogonial gene where LoF is purged and male infertility is sparse in biobanks. |
| **Prior literature** | Annotated as a processed pseudogene in GENCODE and HGNC; testis RNA noted in Bgee; listed in OpenProt (`IP_559521`); two tryptic peptides reported in Zhu et al. 2018 (*Nat. Commun.* 9:903); mixed protein-coding/pseudogene automatic annotation across mammals in NCBI. |
| **Caveats & open items** | Translation start at codon 23 cannot yet be excluded vs codon 1; no single read spans TSS to poly(A) continuously (overlapping Iso-Seq/ONT reads cover the 3' UTR to `AATAAA`); the late-spermatocyte scRNA-seq drop has not yet been benchmarked against genome-wide chrX meiotic silencing (MSCI), and fetal germ cells have not yet been tested; biochemical function and knockout phenotype are untested; optional same-run heavy-labeled synthetic PRM co-elution for multi-difference peptides would complete strict HUPO-HPP PE1 validation. |

---

## Figures

### 1. Retrocopy origin on the X chromosome
![Origin of TATDN2P1 as a mammalian retrocopy of TATDN2](figures/tatdn2p1_origin.png)

*Spliced `TATDN2` mRNA (chr3) retrotransposed into `EFHC2` intron 2 on chrX: 8 exons joined, poly(A) tract kept.*

### 2. Two-domain evolutionary split
![Purifying selection on the C-terminal nuclease domain vs rapid evolution of the N-terminal half](figures/tatdn2p1_selection.png)

*`dN/dS` per half (95% CI): nuclease domain constrained (`0.37`–`0.54`), N-terminal half positively selected (see Fig. 9).*

### 3. Human loss-of-function depletion
![Depletion of loss-of-function variants in gnomAD](figures/tatdn2p1_people.png)

*gnomAD v4.1 loss-of-function variants, observed vs expected on chrX: `TATDN2P1` has 0 of 24.2 (`p = 3e-11`).*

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

*18 spectra match `TATDN2P1` (median cosine **0.96**), not parent `TATDN2` (**0.45**).*

### 9. Recurrent N-terminal positive selection across mammalian clades
![Domain-split positive selection in TATDN2P1 vs purifying parent TATDN2 and clade replication](figures/tatdn2p1_posel.png)

*N-terminal tail peaks at `ω = 1.53` (aa 181–240) and replicates in Primates, Non-primates, and Laurasiatheria; C-term nuclease and parent `TATDN2` are strictly purifying (`p = 1.00`).*

### 10. Human coding variation and biobank PheWAS
![gnomAD v4.1 domain-split coding variants and FinnGen/UKB PheWAS](figures/tatdn2p1_phewas.png)

*gnomAD missense variants cluster in the N-terminal tail (`88` vs `23` in nuclease, `0/6` active-site hits); FinnGen R12 + UKB-TOPMed PheWAS is clean negative (`EFHC2` peak unlinked, `r² ≤ 0.03`).*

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

## Positive-Selection & Clade-Replication Summary (`codeml`)

<details>
<summary>Free-branch-length site tests, independent clade replication, Branch-Site Model A, and confounder controls (click to expand)</summary>

| Dataset / Control | Codons | M0 `ω` (`p` vs 1) | M2a vs M1a `2ΔL` (`p`) | M8 vs M8a `2ΔL` (`p`) |
|---|---:|---:|---:|---:|
| `X27_full_nogap` (27 mammals, aa 1–652) | 457 | 0.651 (`6.4e-22`) | 56.62 (`5.1e-13`) | 42.88 (`2.9e-11`) |
| `X27_Nterm_1_383` (occ50) | 354 | **1.159 (`3.5e-3`)** | **120.20 (`7.9e-27`)** | **60.91 (`3.0e-15`)** |
| `X27_Nterm_nogap` (strict zero-gap) | 189 | **1.237 (`1.1e-3`)** | **43.06 (`4.5e-10`)** | **36.71 (`6.9e-10`)** |
| `X27_Cterm_nogap` (TatD nuclease) | 268 | 0.334 (`1.2e-64`) | 0.00 (`1.00`) | 1.62 (`0.102`) |
| `PRIM16_Nterm` (16 primates) | 352 | **1.260 (`0.023`)** | **28.75 (`5.7e-7`)** | **28.77 (`4.1e-8`)** |
| `NONPRIM11_Nterm_ng` (11 non-primates, nogap) | 220 | **1.203 (`9.6e-3`)** | **36.04 (`1.5e-8`)** | **35.88 (`1.0e-9`)** |
| `LAUR8_Nterm_ng` (8 Laurasiatheria, nogap) | 303 | **1.294 (`4.9e-4`)** | **43.18 (`4.2e-10`)** | **16.99 (`1.9e-5`)** |
| `PAR27_full` (parent `TATDN2` control) | 601 | 0.212 (`2.7e-260`) | 0.00 (`1.00`) | 0.87 (`0.175`) |

- **Branch-Site A (189 zero-gap N-term codons):** Laurasiatheria `2ΔL = 38.68 (p = 2.5e-10)`, Simians `13.79 (p = 1.0e-4)`, Glires `4.34 (p = 0.019)`, Hominoids `2.09 (p = 0.074)`, Human branch alone `p = 1.00`.
- **Confounders:** 6 disjoint simian sister pairs pure 1-nt `dN/dS = 1.754 (p = 8.2e-3)` and non-CpG 1-nt `1.773 (p = 1.7e-2)` vs C-term `0.423 / 0.557`; N-term GC3 (`48.1%`) < C-term (`57.0%`) and parent `TATDN2` (`59.0–73.1%`); `12/19` BEB `≥ 0.95` sites in `X27_full_nogap` have 0 flanking gaps within `±2` codons.

</details>

## Public Data Accessions & Repository Layout

- **Proteomics:** `PXD009737` / `MSV000086491` (normal human testis, 3 proteases), `PXD010154` (Wang et al. 2019), `PXD006291` (Zhu et al. 2018), `PXD002367` / `MSV000082508` (mature sperm negative control).
- **Transcriptomics & Translation:** GTEx v10, adult human testis scRNA-seq (`GSE109037`, 9 runs), ENCODE adult testis RAMPAGE and ONT (`ENCLB314AJG` / `SRR39821035`), normal testis PacBio Iso-Seq (`PRJNA659632`: `SRR12544673`, `SRR12544672`), normal testis Ribo-seq (`PRJEB28810`, 3 donors).
- **Constraint, Evolution & Biobanks:** gnomAD v4.1, 61KJPN, TOPMed, HPRC, FinnGen R12, UKB-TOPMed, UCSC 58-mammal PhyloCSF, Zoonomia / RefSeq mammalian assemblies.
- **`figures/`** — All 10 figures shown above.
- **`data/`** — Machine-readable summary tables (3-protease Prosit HCD validation, parent/gnomAD variant exclusion, PhyloCSF controls, long-read summaries, mammalian orthologs, NCBI chrX mammalian orthologs, testis Ribo-seq summaries, `codeml` positive-selection v2/v3 summaries, gnomAD coding variants, and FinnGen/UKB PheWAS summary).
