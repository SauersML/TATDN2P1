# TATDN2P1

**A working protein-coding gene by the blind check: 0 loss-of-function variants in gnomAD genomes where 24.2 are expected (p 3e-11), an open frame kept across mammals, and translation in the testis of 3 of 3 donors. What the protein does is not tested.**

- **Question:** Is TATDN2P1, a processed copy of TATDN2 on Xp11.3, a protein-coding gene?
- **Answer:** Of 2,987 pseudogenes with enough expected variants, only TATDN2P1 and SIAH1P1 are depleted of loss-of-function variants like living genes (TATDN2P1: 2 seen, 42.8 expected, q 4e-10; both variants lie upstream of the first ATG). The copy is about 100 million years old and open in 172 of 180 placental mammals. The blind check, with its rule fixed beforehand, says yes to all three parts: people (0 loss-of-function variants, 24.2 expected; synonymous 66 of 63.4), evolution (open in 25 of 29 species, dN/dS 0.74), and RNA with ribosomes in testis. It also found two peptides that only this gene encodes, both at q 2e-5.
- **State:** checked blind: yes
- **Known before:** pseudogene in GENCODE and HGNC; RNA in testis (Bgee); listed in OpenProt; NCBI annotates it as coding in many other mammals

| TATDN2P1 | |
|---|---|
| Place (GRCh38) | chrX:44,284,288-44,286,246 (+) |
| Protein, aa | 652 |
| RNA, own start | yes: testis only (GTEx 0.9 TPM); RAMPAGE starts 530-615 nt upstream of the ATG in 2 testes |
| Translation | yes: testis P-sites 556 / 65 / 55 in the three frames, 3 of 3 donors; blind check, only reads that fit nowhere else: 423 / 69 / 62 (p 2e-23), 0 of 356 dead chrX pseudogenes pass the same test |
| Selection | yes: gnomAD v4.1 + 61KJPN + TOPMed 0 stops or frameshifts from the ATG on, about 42 expected; dN/dS 0.74 in 27 species |
| Open in people | 347 of 347 X haplotypes (HPRC) |
| Peptides | 3 at 1 % FDR, 1 to 2 spectra each |
| Against it | dN/dS passes the fixed limit narrowly (upper 95 % limit just under 0.8); its RNA starts 530-615 nt upstream of the ATG, the plan allowed 500; one stop allele in the exomes, which hardly cover the gene (codon 499, 1 of 42,905); activity not tested |
| State | checked blind: yes |

**Corrections and limits:** In blind-check/RESULT.md the ribosome row still has empty placeholders, because that run finished 32 minutes after the text; its output is blind-check/data/ribosomes_rana.txt. An earlier statement that macaques, mangabeys, langurs and owl monkey lost the frame is withdrawn: the alignment broke at a repeat.

## Figures

![Where the gene came from](figures/tatdn2p1_origin.png)
![Only the nuclease half is under selection](figures/tatdn2p1_selection.png)
![No loss-of-function variants in people](figures/tatdn2p1_people.png)
![Open frame kept across mammals](figures/tatdn2p1_mammals.png)
![Ribosomes on the frame in testis](figures/tatdn2p1_ribosomes.png)
![The predicted protein](figures/tatdn2p1_protein.png)

## Files

| Folder | What | From the working folder |
|---|---|---|
| [blind-check](blind-check) | blind check, finished 18 December 2026 | bio-claude/valid/blind-tatdn |
| [searches/pseudogenes-protected-in-people](../../searches/pseudogenes-protected-in-people) | the scan that found it | bio-claude/new/ng-pseudo |

PLAN.md files were written before the numbers were seen. Written by tools/pages.py; edit the entry there.
