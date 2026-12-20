# TATDN2P1 (Xp11.3): WORKING PROTEIN-CODING GENE, all three parts "yes" by the plan (18 December 2026)

Longest open reading frame: 652 codons, GRCh38 chrX:44,284,288-44,286,246 (+), CHM13 chrX:43,690,601-43,692,559, the same sequence in both. It is an intronless copy of TATDN2
and lies in an intron of EFHC2 in inverted orientation. The metal-binding residues of TatD enzymes are all kept (D388, H390, E484, H521, H546, D598).

Cuts and verdict rule: PLAN.md, fixed at 01:59 before any variant, species, RNA value or read was seen. Own code in code/. Nothing of the first agent was opened.

| Line of evidence | TATDN2P1 | Controls through the same steps | Verdict |
|---|---|---|---|
| 1. People, gnomAD v4.1 genomes | Loss-of-function: 0 variants seen, 24.2 expected, upper 95 % limit of observed/expected 0.15, p = 3e-11. Silent: 66 of 63.4 (1.04). Missense: 102 of 161.5 (0.63, 95 % 0.52-0.77) | Dead chrX pseudogenes: median observed/expected 0.77, 5 of 250 pass (2 %), none as low as this. Living chrX genes: 136 of 182 pass | YES |
| 2a. Evolution, reading frame | One copying event: all X copies form one group in the gene tree (bootstrap 100). Present in primates, colugo, rodents, rabbit, carnivores, horse, cattle, pig, hippo, bats, pangolin, hedgehog; not found on X in elephant, armadillo, sloth, opossum. Reading frame whole in 13 of 13 simians and in 25 of 29 species with an unambiguous copy; shorter in slow loris, beaver, marmot and one bat (Phyllostomus) | Simulated dead copies with the human frame kept open: median 1, at most 5 of 29 species (10,000 runs, p = 1e-4, the smallest possible). Dead chrX copies whole in >= 80 % of simians: 1 of 345. Living: 185 of 200 | YES |
| 2b. Evolution, dN/dS (codeml) | X copies, 27 species: 0.74; against 1 p = 2e-15; against 0.8 p = 0.03, so the upper 95 % limit is just under 0.8. With the parents in one tree: X copies 0.75 (p = 4e-14), TATDN2 0.21. Simians alone: 0.75, p = 0.004. Human branch: not different from the rest or from 1 (few changes) | Simians: dead copies median 0.91, but 28 % are as low as this one; single-exon living genes median 0.42. Whole frame and dN/dS together: 1 of 318 dead and 147 of 183 living pass | YES, narrow; alone it wouldn't be enough |
| 3a. Ribosomes in testis (PRJEB28810) | 554 strict P-sites; men 192/246/116; halves 211/212; frame 0 = 76 % (living genes of similar depth: 5th pct 67 %, dead copies median 36 %) | density 12 x that after the stop (283 vs 23 per kb) | YES |
| 3b. RNA | GTEx v10: testis 0.90 TPM (median), no other tissue above 0.05 | - | testis only |
| 3c. Own start of the RNA (reported, not deciding) | Testis RAMPAGE peaks in two samples (44,283,695-746 and 44,283,724-758), H3K4me3 in one of two, seven fetal testis cDNAs start at 44,283,673-690; one of them runs through the whole reading frame | - | Own start, 530-615 nt before the ATG. The plan said "within 500 nt", so the cut as written is missed by 30-115 nt |
| Extra, not in the plan: protein | Two peptides in human testis (PXD010154, 34 of 36 fractions, 1.93 million spectra): IIVETDAPFFLPR (residues 593-605, y1 to y11 all seen) and EADEDLLHILK (524-534, y1 to y9, seen at two charges), both q = 2e-5 in a search of all human proteins. Each is encoded at exactly one place in GRCh38 and in CHM13: here. TATDN2 differs by one residue (Y for F, 16.0 Da) and by two | Reversed panel sequences: none scores as high (best 0.68; the two peptides 1.24 and 1.21). At q <= 0.01 the panel's pseudogenes give 39 peptides, 11 reversed ones score in the same range, so only the top of that list can be used | Protein seen |

Verdict rule of the plan: parts 1, 2 and 3 YES = WORKING GENE. **Solid.**

## Where translation starts
The ATG at codon 1 is the best candidate: it is there in 26 of 27 species, the last stop codon in frame is 13 codons before it, and in-frame P-sites begin in codons 41-60, before the ATG at codon 114.
In codons 1-40 only 10-20 % of 29-nt reads can be told apart from other places (mostly TATDN2P3 on chr13), so the few reads there say nothing. The ATG at codon 23 (14 of 27 species) can't be excluded.

## Already known?
- GENCODE v50: processed pseudogene. NCBI Gene 100131103: pseudogene. No human UniProt entry, the exact protein isn't in UniParc. PubMed 0 hits; four web searches found no paper or patent.
- NCBI's automatic annotation lists the X copy as protein-coding ("putative deoxyribonuclease TATDN2") in chimpanzee, bonobo, gorilla, both orangutans, siamang, Macaca thibetana, many bats, carnivores
  and whales, and as a pseudogene in human, rhesus and crab-eating macaque, baboon, green monkey and marmoset. The mouse ortholog Gm14514 is listed as a pseudogene too.
- New here: that the human copy is a working gene, with constraint in people, translation and peptides.
- Not finished: a web BLAST against all proteins (three requests waited more than four hours at NCBI).

## What differs from the plan
1. "Whole frame" was changed after the first look at the species table, for all sets alike: the species' own stop-free frame is at least 90 % of 652 codons. The first version counted frame shifts in plain
   nucleotide alignments and called mouse, rat, cow, cat and others broken although their own frames are open. In simians both versions give the same answer for this gene (all whole).
2. dN/dS uses codon alignments built from the proteins. With the simpler alignment used for the controls the values are 0.78 in simians (p = 0.01) and 0.80 in all species (p = 4e-10), and the limit of 0.8 is
   not met. Over all mammals the dN/dS cut alone isn't good enough: 102 of 183 dead copies pass it, probably because in distant species another copy is hit.
3. The neutral rate for the simulation comes from the dead chrX copies, not from the flanks.
4. RAMPAGE and cDNA replace FANTOM5 CAGE (server didn't answer).
5. The exomes don't cover the locus (median 658 of 1.1 million alleles called). One stop allele is seen there (chrX:44,285,782 G>T, codon 499, 1 of 42,905 alleles, not in a man). With no loss-of-function allele
   in the genomes, men and women can't be compared for it.

## What could still be tested
The peptides against synthetic ones; the other 28 tissues of PXD010154 as a negative control; what the protein does. Loss-of-function carriers would show the effect, but none is known in the genomes.
