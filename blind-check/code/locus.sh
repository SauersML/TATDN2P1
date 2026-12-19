#!/bin/bash
set -euo pipefail
module load samtools/1.21 ncbi_blast+/2.13.0 python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/ref
G=${MSI_HOME}/bio/transsplice/ref/GRCh38.fa
H=${MSI_HOME}/bio/bchrom/ref/chm13v2.0.fa
T=${MSI_SCRATCH}/genenew-selection/ref/gencode.v50.primary_assembly.annotation.gtf.gz
exec > >(tee $O/locus.txt) 2>&1
zcat $T | grep -E 'gene_name "TATDN2' > t.gtf || true
awk '$3=="gene"||$3=="transcript"' t.gtf
awk '$3!="gene"&&$3!="transcript"' t.gtf | grep TATDN2P | cut -c1-200 || true
python3 locus.py $G $H t.gtf
cp par.fa mrna.fa loc.fa orf.fa $O/ref/; sleep 1
