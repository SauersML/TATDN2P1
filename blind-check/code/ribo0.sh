#!/bin/bash
set -euo pipefail
module load gcc/13.1.0-mptekim 2>/dev/null || module load gcc || true
module load bowtie/1.1.2 python/3.10.10-gcc-13.1.0-ucftoxt minimap2/2.26
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/rb
exec > >(tee $O/ribo0.txt) 2>&1
gcc --version | head -1
gcc -O3 -march=x86-64-v2 -fopenmp -o scan scan.c || gcc -O3 -mpopcnt -fopenmp -o scan scan.c
python3 scantest.py; cp scan $O/rb/scan
python3 targets.py $O
bowtie-build-s -q $O/rb/targets.fa $O/rb/targets
minimap2 -c -x asm5 -t $CPUS --secondary=no ${MSI_HOME}/bio/bchrom/ref/chm13v2.0.fa own.fa > $O/rb/own.paf 2> mm.log || { tail -3 mm.log; exit 4; }
wc -l $O/rb/own.paf; grep -E 'TATDN2' $O/rb/own.paf | cut -f1-12
ls -la $O/rb; sleep 1
