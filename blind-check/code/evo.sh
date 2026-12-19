#!/bin/bash
set -euo pipefail
module load ncbi_blast+/2.13.0 biopython/1.81-gcc-13.1.0-gfzlrrm
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/evo $O/log
for s in $(cat who_*.txt); do
 [ -s $O/evo/$s.json.gz ] && continue
 [ -s $O/x/$s.fna.gz ] || { echo "$s not there"; continue; }
 python3 evo.py $O $s > $O/log/$s.txt 2>&1 || { tail -5 $O/log/$s.txt; exit 3; }
 grep -v -E '^[ACGTN-]+$' $O/log/$s.txt | cut -c1-600
done
sleep 1
