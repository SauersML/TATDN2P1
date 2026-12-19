#!/bin/bash
set -euo pipefail
module load sratoolkit/3.0.0 minimap2/2.26 samtools/1.21
O=${MSI_SCRATCH}/blind-tatdn/rna; mkdir -p $O/lr
G=${MSI_HOME}/bio/transsplice/ref/GRCh38.fa
exec > >(tee $O/long.txt) 2>&1
awk -F'\t' '$2!="cal"{n=split($5,a,","); lo=1e12; hi=0; for(i=1;i<=n;i++){split(a[i],b,"-"); if(b[1]<lo)lo=b[1]; if(b[2]>hi)hi=b[2]} s=lo-2000; if(s<0)s=0; print $3"\t"s"\t"hi+2000"\t"$1}' $O/../rb/targets.tsv > t.bed; wc -l t.bed
for r in $(cat runs_*.txt); do
 curl -fsS -C - --retry 20 --retry-connrefused --retry-delay 30 -o $r.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r
 fastq-dump -Z ./$r.sra 2> dump.log | minimap2 -ax splice:hq --secondary=yes -N 10 -t $CPUS $G - 2> mm.log | samtools view -b -L t.bed -o $r.un.bam -
 samtools sort -o $O/lr/$r.bam $r.un.bam; samtools index -c $O/lr/$r.bam; grep mapped mm.log | tail -1; samtools view -c -F 2308 $O/lr/$r.bam
 echo "$r locus:"; samtools view $O/lr/$r.bam chrX:44270000-44300000 | awk '{print $2,$4,$5,length($10),substr($6,1,150)}' | head -60
 python3 -c "import os,sys;[os.unlink(x) for x in sys.argv[1:]]" $r.sra $r.un.bam
done
sleep 1
