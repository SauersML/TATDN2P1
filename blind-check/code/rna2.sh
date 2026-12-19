#!/bin/bash
set -euo pipefail
module load samtools/1.21
O=${MSI_SCRATCH}/blind-tatdn/rna; mkdir -p $O/enc
exec > >(tee $O/rna2.txt) 2>&1
S=https://encode-public.s3.amazonaws.com
get(){ [ -s $O/enc/$1 ] || { curl -fsS --retry 5 -o $O/enc/$1.part $S/$2/$1 && mv $O/enc/$1.part $O/enc/$1; }; }
get ENCFF768BTV.bed.gz 2016/08/03/15012b56-dd5b-4595-bee2-6177aeb9a8e2
get ENCFF159NDZ.bed.gz 2016/08/03/c15516d5-3df8-494e-8ac6-db8c77326452
get ENCFF244NRV.bed.gz 2020/09/23/7c254d16-ddfa-4caf-84f7-1669edb0f203
get ENCFF612RSR.bed.gz 2020/09/22/eb83dd9a-6795-4e90-92ff-64e818b11793
get ENCFF806TUA.bed.gz 2020/10/06/6d016212-9653-4db1-a95d-157ecc132cd9
get ENCFF914YUP.bed.gz 2020/10/24/68de02ea-8c68-4ecd-9a31-138991ebcfb4
get ENCFF289LWU.bed.gz 2021/02/25/5b4cbd84-b4ed-401b-b719-c25af8896cf5
for f in ENCFF768BTV:RAMPAGE_starts_A ENCFF159NDZ:RAMPAGE_starts_B ENCFF244NRV:H3K4me3_A ENCFF612RSR:H3K4me3_B ENCFF806TUA:DNase_B ENCFF914YUP:DNase_A ENCFF289LWU:ATAC_B; do echo "== ${f#*:}"; zcat $O/enc/${f%:*}.bed.gz | awk '$1=="chrX"&&$3>44274000&&$2<44292000' | cut -c1-200; done
printf 'chrX\t44280000\t44290000\n' > l.bed
for b in 2024/07/01/93e30386-94e9-4129-ba91-1a6504bc6e0a/ENCFF883ISL 2024/07/01/e0bbdde9-9038-45f1-af29-e7aea88b0c5f/ENCFF073KGZ; do echo "== fetal testis long reads $b"; curl -fsS --retry 5 $S/$b.bam | samtools view -L l.bed - | awk '{print $2,$4,$5,length($10),substr($6,1,200)}' > l.txt; wc -l < l.txt; head -40 l.txt; done
sleep 1
