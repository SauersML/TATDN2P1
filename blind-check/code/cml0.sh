#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt iqtree2/2.1.2-gcc-13.1.0-xsnl63s mafft/7.475
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
python3 cml.py $O build 2>&1 | tee $O/cml0.txt
sleep 1
