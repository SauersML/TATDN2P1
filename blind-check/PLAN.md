# blind-tatdn: plan, written 18 December 2026, before any variant, primate genome, RNA value or ribosome read at this locus

Question: is TATDN2P1 (GRCh38 chrX:44,283,916-44,286,246, +, processed pseudogene in GENCODE v50) a working protein-coding gene?
Not opened: new/ng-pseudo/, pseudolive/, any result of genes/genefin-evo.

Seen before this plan
- Longest open frame: chrX:44,284,288-44,286,246 (GRCh38), chrX:43,690,601-43,692,559 (CHM13), 652 codons, identical in both. It starts at the ATG that corresponds to
  Met-126 of TATDN2 (760 aa) and ends at the stop codon of TATDN2. Next longest frame on this strand: 73 codons.
- Identity to TATDN2 mRNA 71-74 %, so an old copy. Two more copies: chr6 TATDN2P2 (86 % to TATDN2), chr13 TATDN2P3 (91 % to the X copy, 73 % to TATDN2).
- One web search: Bgee calls "testis / germline" RNA. So "RNA in testis" is known and doesn't count as a prediction of mine.

## Boring explanations
1. Chosen because it is open: among ~10,000 pseudogenes the longest open frame is always impressive. Answer: frame history in other species, corrected for "open in humans".
2. Reads and RNA belong to TATDN2, TATDN2P3 (91 %) or TATDN2P2. Answer: a read counts only if it fits better here than anywhere else.
3. Constraint in people is only a cold spot for mutation. Answer: silent and noncoding neighbors, same contexts.
4. Testis transcribes nearly everything and ribosomes also read dead copies. Answer: 200 dead copies through the same steps.
5. It was alive for a long time and died in humans recently. Answer: people (gnomAD) and the human branch apart from the rest of the tree.

## Controls, drawn by rule (seed 1), same steps for all
- LIVING: 200 chrX genes outside PAR (MANE Select, CDS 600-6,000 nt), random. Single-exon ones reported apart (retrogenes are the fair comparison).
- DEAD: 200 chrX processed pseudogenes (GENCODE v50) outside PAR, blastx alignment to a parental protein over >= 100 codons, at least 2 frame breaks, no overlap with a coding exon. Too few on chrX: all
  of chrX for part 1, filled up from the autosomes for parts 2 and 3.
- Frame of a dead copy = the parent's frame carried over by the alignment.
- If more than 10 % of DEAD pass as YES or fewer than half of LIVING pass as YES in a part, that part's cut isn't good enough and I say so.

## Part 1. People (gnomAD v4.1 genomes, 76,215 people; exomes 730,947 if the locus is in their call regions)
- Every possible SNV: trinucleotide context x base change (CpG split). Rate = share of possible SNVs that are seen (PASS, AF < 0.1 %), from the DEAD copies of chrX; local factor from noncoding sites within
  50 kb. Indels: frameshift and in-frame per bp from the DEAD copies.
- Numbers: observed / expected (O/E) for silent, missense, stop gained, frameshift, stop + frameshift (LoF), with exact Poisson limits. Highest frequency of any LoF allele, by population. XY and XX apart:
  LoF alleles in men (one X) against silent alleles of the same frequency class in men.
- YES: LoF O/E <= 0.5, upper 95 % limit < 0.8, p < 0.001 (one-sided against 1), silent O/E between 0.8 and 1.2, lower than 95 % of DEAD; and no LoF allele above 1 % worldwide.
- NO: LoF O/E interval contains 1 and excludes 0.6; or a LoF allele that removes > 10 % of the protein at >= 5 % in any large population.
- CAN'T TELL: the rest (also if fewer than 8 LoF are expected).

## Part 2. Evolution
- The copy in chimpanzee, bonobo, gorilla, both orangutans, siamang, macaque (T2T genomes on the cluster), then further monkeys, tarsier, lemurs, rodents, dog, cow, horse, elephant, armadillo, opossum. Homology by
  position: both neighbor genes (NDP, EFHC2) or unique flanks, not only best hit. Age = deepest split with the copy at the same place.
- Frame in each species: whole = same start (or an ATG within 30 codons), no stop, no frameshift, >= 90 % of the length.
- Simulation: the real sequence at the first node at which it exists, 10,000 dead copies along the tree with the local neutral rate (flanks, same species) for substitutions and indels; only runs in which human
  stays open are kept. Statistic: number of species with a whole frame.
- dN/dS with codeml on X copies, TATDN2 of the same species, chr13 copies: apart for the copy's stem, crown, great apes, human branch. LRT against 1.
- LIVING and DEAD through the same extraction: share of species with whole frame, and pairwise dN/dS human-macaque (and human-orangutan).
- YES: whole frame in >= 80 % of the species that have the locus, across at least two splits outside the great apes, simulation p < 0.001, and crown dN/dS < 1 with p < 0.001 and upper 95 % limit < 0.8.
- NO: simulation p > 0.05 or crown dN/dS interval contains 1 and excludes 0.7.
- CAN'T TELL: the rest. Separate sentence for the human branch (alive until when).

## Part 3. Is it made
- Ribosome reads of three men (testis), only D1-D3.ribo.clean.fq.gz. Read = 26-34 nt, compared with both genomes (GRCh38 and CHM13) and all spliced transcripts, up to 3 mismatches. STRICT: <= 1 mismatch
  here and at least 2 more everywhere else. LOOSE: strictly fewer mismatches here than anywhere else. P-site offsets from annotated genes, not from this one.
- Numbers: strict P-sites, donors, codons hit, frame-0 share, density ORF / 3' UTR, start and stop.
- YES: >= 30 strict P-sites in the ORF, >= 2 men, both halves of the ORF, frame-0 share > 1/3 with p < 0.001 and not below the 5th percentile of LIVING genes with similar counts, density >= 3 x that after the stop;
  and rank above 95 % of DEAD for in-frame density.
- NO: >= 30 strict in-frame P-sites expected from its testis RNA (10th percentile of LIVING translation efficiency) and less than a fifth seen, or frame-0 interval under 0.45.
- CAN'T TELL: the rest.
- RNA by tissue: GTEx (reads that fit only here), full-length testis cDNA (start, introns), CAGE start site within 500 nt upstream of the ORF and not one of a neighbor gene. OWN START: YES if a CAGE peak or >= 3 full-length
  cDNAs start in the same 100 nt; NO if RNA reads run through from upstream; CAN'T TELL otherwise. This doesn't decide the verdict of part 3, it is reported.

## Part 4. Known already? 15 minutes: GENCODE newest, RefSeq, UniProt by sequence (also TrEMBL), papers, patents.

## Verdict
- WORKING GENE: parts 1, 2 and 3 YES. LIKELY: two YES, the third CAN'T TELL. DEAD: parts 1 and 2 NO. DYING IN HUMANS: part 2 YES, part 1 NO. Else OPEN, with what is missing.
