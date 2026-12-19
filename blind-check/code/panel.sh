#!/bin/bash
set -euo pipefail
module load samtools/1.21 ncbi_blast+/2.13.0 python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/ref
exec > >(tee $O/panel.txt) 2>&1
R=${MSI_SCRATCH}/blind-siah/ref
G=${MSI_HOME}/bio/transsplice/ref/GRCh38.fa
T=${MSI_SCRATCH}/genenew-selection/ref/gencode.v50.primary_assembly.annotation.gtf.gz
python3 panel.py prep $G $T $R/MANE.ensembl_genomic.gtf.gz $O/ref
gunzip -c $R/MANE.ensembl_protein.faa.gz > mane.faa
makeblastdb -in mane.faa -dbtype prot -out mane > /dev/null
blastx -query ps.fa -db mane -strand plus -evalue 1e-10 -seg no -max_target_seqs 5 -num_threads $CPUS -outfmt "6 qseqid sseqid pident length qstart qend sstart send slen bitscore qseq sseq" > bx.tsv; cp bx.tsv $O/ref/bx.tsv
wc -l bx.tsv
python3 panel.py dead $G $T $R/MANE.ensembl_genomic.gtf.gz $O/ref
sleep 1
