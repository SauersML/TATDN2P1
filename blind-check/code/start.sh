#!/bin/bash
set -euo pipefail
module load gcc/13.1.0-mptekim 2>/dev/null || module load gcc || true
module load python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin OMP_NUM_THREADS=$CPUS
O=${MSI_SCRATCH}/blind-tatdn
python3 start.py $O 2>&1 | tee $O/start.txt
sleep 1
