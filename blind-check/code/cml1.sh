#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt paml/4.6
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn
one(){ mkdir -p w_$1; cp *.py w_$1/; cd w_$1; python3 cml.py $O run $1 $2 $3 $4 > $O/cml/$1.txt 2>&1 || { echo "failed $1"; tail -c 1200 $O/cml/$1.txt; }; }
export -f one; export O
cat runs*.lst | xargs -P $CPUS -L 1 bash -c 'one $0 $1 $2 $3'
grep -h RUN $O/cml/*.txt
sleep 1
