#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt paml/4.6
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
python3 evo4.py $O 2>&1 | tee $O/evo4.txt
sleep 1
