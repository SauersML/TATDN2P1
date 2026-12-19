#!/bin/bash
set -euo pipefail
module load python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin RAYON_NUM_THREADS=$CPUS
O=${MSI_SCRATCH}/blind-tatdn; M=${MSI_SCRATCH}/newgenes/l10a/mzml/P1/WANG19_01280; mkdir -p $O/ms
exec > >(tee $O/ms/prot.txt) 2>&1
one(){ n=$(zcat "$1" | awk '/<spectrum /{n++} /<\/mzML>/{e=1} END{if(!e) exit 1; print n}') || { echo "not complete: $1"; exit 1; }; echo "$n $(basename $1)"; }; export -f one
printf '%s\n' $M/*.mzML.gz | xargs -P $CPUS -I{} bash -c 'one {}' > n.txt || { cat n.txt; exit 1; }
awk '{s+=$1; if($1<5000) print "few spectra",$0} END{print NR" runs, "s" spectra"}' n.txt
python3 prot.py $O
python3 - <<'P'
import json,glob
f=sorted(glob.glob("${MSI_SCRATCH}/newgenes/l10a/mzml/P1/WANG19_01280/*.mzML.gz"))
json.dump({"database":{"bucket_size":32768,"enzyme":{"missed_cleavages":2,"min_len":7,"max_len":40,"cleave_at":"KR","restrict":"P","c_terminal":True},"fragment_min_mz":150.0,"fragment_max_mz":2000.0,"peptide_min_mass":600.0,"peptide_max_mass":4500.0,"ion_kinds":["b","y"],"min_ion_index":2,"static_mods":{"C":57.0215},"variable_mods":{"M":[15.9949],"[":[42.0106]},"max_variable_mods":2,"decoy_tag":"rev_","generate_decoys":True,"fasta":"db.fa"},"precursor_tol":{"ppm":[-10,10]},"fragment_tol":{"ppm":[-20,20]},"isotope_errors":[0,1],"deisotope":True,"min_peaks":15,"max_peaks":150,"min_matched_peaks":4,"report_psms":1,"output_directory":"out","mzml_paths":f},open("s.json","w"))
P
${MSI_SCRATCH}/blind-ank2/bin/sage s.json --batch-size $CPUS 2>&1 | grep -v "^$" | tail -12
python3 protana.py $O
sleep 1
