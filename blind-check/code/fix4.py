import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/"); s=open(d+"ribo.py").read()
i=s.index("own=C.defaultdict(lambda"); j=s.index("J={}\n"); s=s[:i]+'ownc={}\nfor l in open(R+"own.tsv"):\n    a=l.split("\\t"); ownc[a[0]]=(a[1],int(a[2]),int(a[3]))\n'+s[j:]
open(d+"ribo.py","w").write(s)
r=open(d+"ribo.sh").read().replace("zcat /scratch","for i in $(seq 50); do [ -s $O/rb/own.tsv ] && break; sleep 30; done\nzcat /scratch",1); r=r.replace("module load bowtie","module load gcc/13.1.0-mptekim 2>/dev/null || module load gcc || true\nmodule load bowtie",1); open(d+"ribo.sh","w").write(r)
