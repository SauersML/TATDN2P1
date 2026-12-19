#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/ms; m=$(cat part_*.txt)
[ "$m" = "0/1" ] && { python3 prot.py $O; python3 pep.py $O near 2>&1 | tee $O/ms/near.txt; }
python3 pep.py $O $m 2>&1 | tee $O/ms/pep_${m/\//_}.txt
sleep 1
