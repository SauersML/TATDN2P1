#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt iqtree2/2.1.2-gcc-13.1.0-xsnl63s
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
python3 evo2.py $O 2>&1 | tee $O/evo2.txt
sleep 1
