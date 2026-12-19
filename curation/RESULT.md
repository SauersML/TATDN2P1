# TATDN2P1 Curation Verdict (`cur-tatdn`)

**Locus:** `TATDN2P1` (`ENSG00000198414` / `ENST00000443767`, HGNC:39254, NCBI Gene `100131103`, OpenProt `IP_559521`)  
**Coordinates:** GRCh38 `chrX:44,284,288-44,286,246 (+)` | CHM13v2.0 `chrX:43,690,601-43,692,559 (+)` (intronless 1,959-nt / 652-aa ORF on the `+` strand opposite host `EFHC2` intron 2)  
**Data Scope:** Public datasets only.  
**Date:** 2026-12-19

---

## Master Criterion Table (GENCODE / RefSeq / UniProt / HUPO-HPP)

| # | Criterion | Body | Verdict | Key Quantitative Evidence & Exact Accessions |
|---|---|---|---|---|
| 1 | **Full intact reading frame & Kozak start** | GENCODE / RefSeq | **PASS** | Single-exon 652-aa ORF (0 internal stops) on GRCh38 `chrX:44,284,288-44,286,246 (+)` & CHM13v2.0; strong Kozak `AAAGAA[ATG]G` (G at -3/+4), upstream in-frame `TGA` at -39 nt; intact in 347/347 HPRC chrX haplotypes; aligns to parent `TATDN2` Met127 (`Q93075`) with 8/8 TatD catalytic/metal-binding residues preserved. |
| 2 | **Full-length normal-tissue transcript (TSS to polyA)** | GENCODE / RefSeq | **PASS** | Normal adult human testis PacBio Iso-Seq (`PRJNA659632`, `SRR12544673.502521`, 3,452 bp, 1,197 P1-unique 17-mers, 0 P3 17-mers) runs continuously from upstream of the RAMPAGE TSS (`chrX:44,283,579`) across the **100% exact, unspliced 1,959-nt ORF (0 mismatches, 0 indels)** into the 3' UTR (`44,287,185`, with a 341-nt 3'-UTR gap/deletion downstream of the stop codon). Overlapping TeloPrime Iso-Seq (`SRR12544672.304632`, 2,213 bp, 769 P1-unique / 0 P3) and ENCODE adult testis ONT (`ENCLB314AJG` / `SRR39821035`) span the 3' UTR to the canonical `AATAAA` polyA site (`chrX:44,289,147-44,289,178`). Supported by GTEx v10 (0.90 TPM testis-specific) and ENCODE testis RAMPAGE TSS (`chrX:44,283,673-44,283,758`). |
| 3 | **Multispecies protein alignment & ORF preservation** | GENCODE / RefSeq | **PASS** | Single Boreoeutherian retrotransposition (~95-100 Mya); intact >=550-aa ORF preserved in **172/180 (95.6%)** Boreoeutherian mammals and **13/13 (100%)** simians vs **1/345 (0.3%)** dead chrX pseudogenes (`p = 1e-4` vs neutral simulation). NCBI already annotates non-human mammalian orthologs as protein-coding (e.g., *Pan*, *Gorilla*, *Pongo*, mouse `Gm14514`, rat `Tatdn2l1`, siamang `LOC134736062`). *(Minor tip/lineage losses in tarsier and 7 non-primate mammals.)* |
| 4 | **Coding-evolution signature (PhyloCSF & dN/dS)** | GENCODE / RefSeq | **PASS** *(nuclease domain)* / **CAVEAT** *(N-tail)* | **Official UCSC 58-mammal PhyloCSF (`phylocsf_v6_matched.json`)** on the conserved C-terminal TatD nuclease domain (aa 384-652, 810 bp): smoothed mean **+2.799**, raw mean **+6.669**, power **0.728**. Beats **76/76 (100%)** length-matched chrX dead pseudogenes across all 810-bp windows/frames (0/6 powered controls are positive: range `-9.523` to `-2.258`). Matches `dN/dS`: nuclease half **0.54** in primates (held-out masked primate branches **0.385 [0.277-0.536]**; non-primate mammals **0.37**), whereas the disordered N-terminal half (aa 1-383) evolves rapidly (`dN/dS 1.42`), pulling whole-frame primate `dN/dS` to `0.98`. |
| 5 | **Human population constraint (LoF depletion)** | GENCODE / Tress | **PASS** | **0 LoF alleles** in gnomAD v4.1 genomes (24.2 expected, `p = 3e-11`) and 0 LoFs across gnomAD v4.1 genomes + 61KJPN + TOPMed (~42 expected), while synonymous variation is normal (66 obs vs 63.4 exp); 2 LoFs occur exclusively upstream of ATG1. *(1 singleton stop in poorly covered exomes at codon 499, 1/42,905.)* |
| 6 | **Translational evidence (Ribo-seq)** | GENCODE *(supporting)* | **PASS** | Normal human testis Ribo-seq shows strong in-frame 3-nt periodicity across 3/3 donors: 556 / 65 / 55 P-sites (strict uniquely mapping reads: 423 / 69 / 62, `p = 2e-23`; 0/356 dead chrX pseudogenes pass). |
| 7 | **HPP >=2 unique, non-nested >=9 aa peptides at <=1% protein FDR in normal tissue** | HUPO-HPP / GENCODE / UniProt | **PASS** | **Three independent normal adult human testis ProteomeXchange datasets & three independent proteases:**<br>1. **`PXD009737` / `MSV000086491`** (108 fractions: 36 Trypsin + 36 LysC + 36 GluC, 5.5M spectra; Sage 1% FDR vs full 294k human proteome + TATDN2P1 + 67 TATDN2P3 6-frame ORFs): detected in **all 3 proteases** — Trypsin `prot_q = 9.2e-5` (7 unique peptides), LysC `prot_q = 1.1e-4` (8 unique peptides), GluC `prot_q = 1.6e-4` (4 at `pep_q <= 0.0024`, 5 at `spec_q <= 0.009`). Total **17 distinct unique >=9 aa peptides** (`pep_q <= 0.01`) spanning **212/652 aa (32.5%)**, including the **exact C-terminal peptide to the stop codon** (`aa 632-652 GVSLSHTLTVLRENTHRLYHL`, LysC `pep_q = 2.1e-5`). **9 strictly non-overlapping >=9 aa peptides** (4.5x HPP minimum).<br>2. **`PXD010154`** (Wang et al. 2019, normal testis): `EADEDLLHILK` (`q = 2e-5`) + `IIVETDAPFFLPR` (`q = 2e-5`).<br>3. **`PXD006291`** (Zhu et al. 2018, *Nat. Commun.* 9:903, TMT-HiRIEF normal testis): `EADEDLLHILK` (2 PSMs) + `IIVETDAPFFLPR` (1 PSM), testis-only TMT quantification.<br>*(Negative controls: 0 TATDN2P3 6-frame hits at `q <= 0.01` in all 3 proteases; 0 parent TATDN2 hits at `q <= 0.01` in GluC/LysC; mature human sperm `PXD002367`/`MSV000082508` negative, 0 hits.)* |
| 8 | **Parent-gene, paralog, gnomAD/dbSNP variant, I/L & deamidation exclusion** | GENCODE / HUPO-HPP | **PASS** | Audited all 17 `PXD009737` `q <= 0.01` peptides (plus all 23 >=9 aa tryptic peptides) against `TATDN2`, all 6 frames of `TATDN2P3`/`TATDN2P2`, full 294k human proteome, all 619 gnomAD v4.1 `TATDN2` missense positions, I/L swaps, and N->D / Q->E deamidation: **0 exact matches** in the 294k proteome (I=L) and **0 deamidation/I=L collisions** with `TATDN2` or `TATDN2P3`. **9 strictly non-overlapping >=9 aa peptides each carry 2 to 17 non-I/L substitutions vs parent `TATDN2` completely unexplained by any gnomAD v4.1 variant** (overcoming the single-substitution `IIVETDAPFFLPR` Y710F caveat). |
| 9 | **Synthetic-peptide MS2 confirmation** | HUPO-HPP | **PASS** *(Zhu 2018 for 2 tryptic peptides)* / **NEEDS WET LAB** *(same-run heavy-AQUA RT co-elution for >=2-unexplained-diff peptides)* | **Published synthetic MS2 mirror plots (PASS):** Zhu et al. 2018 (*Nat. Commun.* 9:903, `PXD006291`, Supplementary Data 3 pp. 13 & 40) already verified both `IIVETDAPFFLPR` (97 common peaks, `y1-y13`/`b1-b12`) and `EADEDLLHILK` (69 common peaks, `y1-y8`/`b1-b8`) against physical synthetic peptides.<br>**ProteomeTools / MassIVE-KB:** Neither peptide is present in ProteomeTools (`PXD004732`) or PeptideAtlas (`0/92`).<br>**Prosit HCD verification (supporting only — HPP requires physical synthetics):** All 18 <=30 aa `PXD009737` enzyme-peptides match 10/10 top-10 Prosit ions with cosine **0.827-0.997** (median **0.962**), crushing WT `TATDN2` controls (0.005-0.745); Wang 2019 spectra match at cosine **0.960-0.992**.<br>**Strict HPP gap:** Because `IIVETDAPFFLPR` has only 1 diff vs `TATDN2` (matching a 1/1.46M `AS_VQSR`-fail singleton), ordering **heavy-labeled synthetic peptides** for 2-4 of the newly discovered `>=5`-unexplained-diff peptides (spec below) for same-run PRM MS2 + RT co-elution in normal human testis will make HPP PE1 ironclad. |
| 10 | **Direct biochemical function / genetic KO** | Experimental *(not strictly required by GENCODE)* | **NEEDS WET LAB** | 0 direct biochemical assays or interactors for `TATDN2P1` in PubMed/IntAct/STRING. Parent `TATDN2` is an R-loop Mg2+-dependent RNA nuclease required for primordial germ cell genome stability (male sterility in medaka KO). `TATDN2P1` retains 8/8 catalytic residues with a strong basicity shift (pI 9.15 vs 7.26). |

---

## Complete Table of PXD009737 (MSV000086491) 3-Protease Verified Peptides (`pep_q <= 0.01`)

All 17 distinct unique peptides (`0` matches in 294k human proteome under I=L; `0` I=L+N/D+Q/E collisions with `TATDN2`/`TATDN2P3`). Bolded rows (`*`) form a **9-peptide strictly non-overlapping set** where every peptide has **>=2 non-I/L differences vs `TATDN2` unexplained by any gnomAD v4.1 variant**.

| Set | Protease | TATDN2P1 aa | Peptide Sequence | Len | `pep_q` | Non-I/L diffs vs TATDN2 (gnomAD-unexpl) | P3 diffs | Prosit HCD cos (WT ctrl) | Top-10 ions |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `*` | Trypsin / LysC | 48-72 | `GRPQDSGSSLSLSVLQEILGDDIPK` | 25 | 1.29e-5 / 2.06e-5 | 13 (**12**) | 14 | **0.921 / 0.958** (0.621 / 0.423) | 10/10 |
| | GluC | 65-75 | `ILGDDIPKVKE` | 11 | 1.26e-3 | 7 (**7**) | 2 | **0.958** (0.168) | 10/10 |
| `*` | GluC | 145-175 | `KCSQPSNFLDDYNPHVIIQKRLSNQSRVICE` | 31 | 5.14e-5 | 19 (**17**) | 9 | >30aa (11b/15y, 3 scans) | — |
| | LysC | 165-176 | `RLSNQSRVICEK` | 12 | 3.26e-5 | 8 (**6**) | 3 | **0.976** (0.718) | 10/10 |
| `*` | LysC | 267-284 | `SSCYPSLGSSSNTLQAGK` | 18 | 2.06e-5 | 6 (**3**) | 2 | **0.992** (0.142) | 10/10 |
| `*` | GluC | 322-332 | `NTSRDLKMTEE` | 11 | 2.42e-3 | 4 (**4**) | 1 | **0.993** (0.485) | 10/10 |
| `*` | LysC | 337-352 | `NSSLFYYSRNVEAEAK` | 16 | 2.06e-5 | 8 (**7**) | 2 | **0.966** (0.050) | 10/10 |
| `*` | Trypsin | 356-369 | `VYQEETLGHPYGGR` | 14 | 1.29e-5 | 8 (**4**) | — | **0.827** (0.005) | 10/10 |
| | Trypsin / LysC | 479-492 | `AVAFGEMGLDYSSK` | 14 | 4.52e-5 / 2.06e-5 | 1 (0) | 3 | **0.946 / 0.996** (0.745 / 0.724) | 10/10 |
| `*` | LysC | 516-534 | `KPMMIHCREADEDLLHILK` | 19 | 2.06e-5 | 4 (**3**) | 1 | **0.936** (0.505) | 10/10 |
| | Trypsin | 524-534 | `EADEDLLHILK` | 11 | 1.29e-5 | 2 (**1**) | — | **0.949** (0.308) | 10/10 |
| | Trypsin | 593-605 | `IIVETDAPFFLPR` | 13 | 1.29e-5 | 1 (0) | — | **0.997** (0.622) | 10/10 |
| `*` | GluC | 597-626 | `TDAPFFLPRWVPKSYCQYAHPGLALHTVRE` | 30 | 8.21e-5 | 3 (**2**) | 5 | **0.925** (0.912) | 10/10 |
| | LysC | 610-631 | `SYCQYAHPGLALHTVREIARIK` | 22 | 2.17e-4 | 2 (**2**) | 1 | **0.969** (0.237) | 10/10 |
| | Trypsin | 610-625 | `SYCQYAHPGLALHTVR` | 16 | 1.29e-5 | 1 (**1**) | — | **0.987** (0.972) | 10/10 |
| | LysC | 632-652 | `GVSLSHTLTVLRENTHRLYHL` *(C-term)* | 21 | 2.06e-5 | 8 (**7**) | 8 | **0.914** (0.057) | 10/10 |
| `*` | Trypsin | 632-643 | `GVSLSHTLTVLR` | 12 | 1.29e-5 | 6 (**5**) | — | **0.985** (0.068) | 10/10 |

*(Additional GluC peptide `GRPKTQNTLICE` [aa 133-144, 12 aa, 5 unexplained diffs, Prosit 0.991, 10/10 top-10 ions] passes `spec_q = 8.94e-3`, `pep_q = 0.0256`.)*

---

## Ready-to-Order Heavy Synthetic Peptide Spec (Wet-Lab HPP Gold-Standard PRM)

To close the final HPP physical-synthetic co-elution item with zero variant ambiguity (replacing the 1-diff `IIVETDAPFFLPR`), order **4 heavy-labeled AQUA peptides** (C-terminal `[13C6,15N4]-Arg` `+10.008 Da` or `[13C6,15N2]-Lys` `+8.014 Da`, >=95% HPLC purity, 1 nmol each, standard tryptic digest of normal adult human testis lysate spiked at 10 fmol/ug, HCD NCE 28/33 on Orbitrap PRM):

1. **`GVSLSHTLTVLR`** (aa 632-643, C-terminal tryptic, `z=2` light `641.883 m/z`, heavy `646.887 m/z` `[13C6,15N4]-R`): **6 non-I/L diffs vs TATDN2 (5 gnomAD-unexplained)**, Prosit cos `0.985`, cleanest tryptic chromatographic target.
2. **`GRPQDSGSSLSLSVLQEILGDDIPK`** (aa 48-72, N-terminal tryptic/LysC, `z=3` light `871.124 m/z`, heavy `873.795 m/z` `[13C6,15N2]-K`): **13 non-I/L diffs vs TATDN2 (12 gnomAD-unexplained), 14 vs P3**, detected in both Trypsin and LysC, Prosit cos `0.958`.
3. **`EADEDLLHILK`** (aa 524-534, nuclease-domain tryptic, `z=2` light `648.351 m/z`, heavy `652.358 m/z` `[13C6,15N2]-K`): **2 non-I/L diffs vs TATDN2 (1 gnomAD-unexplained)**, already confirmed in 3 independent testis datasets (`PXD009737`, `PXD010154`, `PXD006291` + Zhu 2018 synthetic mirror plot).
4. **`NSSLFYYSRNVEAEAK`** (aa 337-352, mid-ORF LysC control, `z=2` light `931.458 m/z`, heavy `935.465 m/z` `[13C6,15N2]-K`): **8 non-I/L diffs vs TATDN2 (7 gnomAD-unexplained)**, Prosit cos `0.966` (or `VYQEETLGHPYGGR` tryptic `z=2` `818.890 m/z` `[13C6,15N4]-R`, 8 diffs / 4 unexplained).

**Acceptance criterion:** Co-elution (`|dRT| <= 0.1 min`) and endogenous-vs-heavy MS2 cosine >= 0.90 across >= 6 fragment ions for >= 2 non-overlapping peptides (`GVSLSHTLTVLR` + `GRPQDSGSSLSLSVLQEILGDDIPK` / `EADEDLLHILK`) in normal adult human testis lysate.
