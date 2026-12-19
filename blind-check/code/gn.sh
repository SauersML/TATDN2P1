#!/bin/bash
set -euo pipefail
module load bcftools/1.21 python/3.10.10-gcc-13.1.0-ucftoxt
export PATH=$PATH:/usr/bin
O=${MSI_SCRATCH}/blind-tatdn; mkdir -p $O/gn
exec > >(tee $O/gn.txt) 2>&1
for i in $(seq 40); do [ -s $O/ref/panel.json ] && break; sleep 60; done
python3 - $O <<'P'
import json,sys
O=sys.argv[1]; P=json.load(open(O+"/ref/panel.json")); R=[(44233000,44337000)]
for d in P:
    if d["chrom"]!="chrX": continue
    if d["kind"] in("dead","few"): R.append((d["tstart"]-300,d["tend"]+300))
    else:
        g=sorted(x for c in d["codons"] for x in c); a=g[0]
        for x,y in zip(g,g[1:]+[10**12]):
            if y-x>50: R.append((a-25,x+26)); a=y
R.sort(); M=[]
for a,b in R:
    if M and a<=M[-1][1]+2000: M[-1][1]=max(M[-1][1],b)
    else: M.append([a,b])
n=len(M); print("regions",n,"bases",sum(b-a for a,b in M))
for k in range(8): open(f"r{k}.bed","w").write("".join("chrX\t%d\t%d\n"%tuple(m) for m in M[k*n//8:(k+1)*n//8]))
P
F='%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%AC\t%AN\t%AF\t%AC_XX\t%AN_XX\t%AC_XY\t%AN_XY\t%nhomalt_XX\t%AF_grpmax\t%grpmax\t%AC_afr\t%AN_afr\t%AC_nfe\t%AN_nfe\t%AC_eas\t%AN_eas\t%AC_sas\t%AN_sas\t%AC_amr\t%AN_amr\t%lcr\t%segdup\n'
for k in genomes exomes; do
 U=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/$k/gnomad.$k.v4.1.sites.chrX.vcf.bgz
 curl -fsS --retry 5 -o $k.tbi $U.tbi
 for i in 0 1 2 3 4 5 6 7; do ( for t in 1 2 3; do bcftools query -R r$i.bed -f "$F" "$U##idx##$k.tbi" > $k.$i.tsv 2> $k.$i.err && break; echo "try $t part $i: $(tail -1 $k.$i.err)"; sleep 20; [ $t -lt 3 ] || touch bad; done ) & done; wait
 [ ! -e bad ] || exit 5
 cat $k.[0-7].tsv | sort -u -k2,2n -k3,3 -k4,4 | gzip > $O/gn/$k.part && mv $O/gn/$k.part $O/gn/$k.tsv.gz
 echo "$k variants $(zcat $O/gn/$k.tsv.gz | wc -l)"
done
cat r?.bed > $O/gn/regions.bed
sleep 1
