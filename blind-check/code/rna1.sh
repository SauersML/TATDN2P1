#!/bin/bash
set -euo pipefail
O=${MSI_SCRATCH}/blind-tatdn/rna; mkdir -p $O
exec > >(tee $O/rna1.txt) 2>&1
curl -fsS --retry 5 -o $O/gtex10.gct.gz https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz || echo "no v10"
curl -fsS --retry 5 -o $O/gtex8.gct.gz https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz || echo "no v8"
for f in $O/gtex10.gct.gz $O/gtex8.gct.gz; do [ -s $f ] || continue; echo "== $f"; zcat $f | awk -F'\t' 'NR==3{for(i=3;i<=NF;i++)h[i]=$i} NR>3&&($2~/^TATDN2/||$2=="NDP"||$2=="EFHC2"){printf "%s %s:",$1,$2; for(i=3;i<=NF;i++) if($i>0.05) printf " %s=%s",h[i],$i; print ""}'; done
curl -fsS --retry 5 -m 1200 -o $O/f5.bed.gz https://fantom.gsc.riken.jp/5/datafiles/reprocessed/hg38_latest/extra/CAGE_peaks/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz || echo "no fantom"
[ -s $O/f5.bed.gz ] && zcat $O/f5.bed.gz | awk '$1=="chrX"&&$2>44270000&&$3<44300000' || true
sleep 1
