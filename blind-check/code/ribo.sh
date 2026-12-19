#!/bin/bash
set -euo pipefail
module load gcc/13.1.0-mptekim 2>/dev/null || module load gcc || true
module load bowtie/1.1.2 python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin LC_ALL=C
gcc -O3 -march=native -fopenmp -o scan scan.c
D=$(cat donor_*.txt); O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/rb
exec > >(tee $O/rb/$D.txt) 2>&1
zcat ${MSI_SCRATCH}/genefin-evo/testis/$D.ribo.clean.fq.gz | awk 'NR%4==2{t++; n[length($0)]++; if(length($0)>=26&&length($0)<=34&&$0!~/N/) print}END{printf "reads %d :",t > "len.txt"; for(i=15;i<60;i++) printf " %d:%d",i,n[i] > "len.txt"}' | sort -S $((MEM_GB*6/10))G --parallel=$CPUS --compress-program=gzip -T . | uniq -c | awk '{print ">"NR"_"$1"\n"$2}' | gzip -1 > r.fa.gz
cat len.txt; echo; ls -la r.fa.gz | awk '{print $5}'
zcat r.fa.gz | bowtie-align-s -p 2 -v 1 -a --suppress 6,7 -f $O/rb/targets - 2> t.log | OMP_NUM_THREADS=$CPUS python3 ribo.py $O $D
cat t.log
sleep 1
