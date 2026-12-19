#!/bin/bash
set -euo pipefail
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/x
exec > >(tee -a $O/fetchx.txt) 2>&1
cat sp*.tsv | while read n acc u; do
 [ -s $O/x/$n.fna.gz ] && continue
 b=$(basename $u); f=""
 d=$u${b}_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA
 for c in chrX chrX_mat chrX_hap1 chrX_pat; do
  curl -fsS -C - --retry 5 --retry-delay 20 -o $n.gz $d/$c.fna.gz 2> err && { f=$c; break; } || true
 done
 [ -n "$f" ] || { echo "$n none: $(curl -fsS --retry 3 $d/ 2>/dev/null | grep -oE 'chr[^"<>/]*fna.gz' | sort -u | head -45 | tr '\n' ' ' || true)"; continue; }
 mv $n.gz $O/x/$n.fna.gz; echo "$n $f $(stat -c %s $O/x/$n.fna.gz) $(zcat $O/x/$n.fna.gz | head -1)"
done
sleep 1
