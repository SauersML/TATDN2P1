#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
python3 rana.py $O 2>&1 | tee $O/rana.txt
sleep 1
