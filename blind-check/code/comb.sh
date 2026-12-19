#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
python3 comb.py $O 2>&1 | tee $O/comb.txt
sleep 1
