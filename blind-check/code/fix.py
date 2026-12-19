import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/")
s=open(d+"locus.sh").read()
s=s.replace("zcat $T","exec > >(tee $O/locus.txt) 2>&1\nzcat $T").rstrip()+"\ncp par.fa mrna.fa loc.fa orf.fa $O/ref/; sleep 1\n"
open(d+"locus.sh","w").write(s)
