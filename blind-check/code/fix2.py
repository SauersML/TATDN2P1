import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/")
def sub(f,*r):
    s=open(d+f).read()
    for a,b in r: assert s.count(a)==1,(f,a,s.count(a)); s=s.replace(a,b)
    open(d+f,"w").write(s)
sub("panel.py",('    if a[2]=="CDS": ex[t].append((int(a[3])-1,int(a[4]))); names','    if a[2]=="stop_codon": ex[t].append((int(a[3])-1,int(a[4])))\n    if a[2]=="CDS": ex[t].append((int(a[3])-1,int(a[4]))); names'),
 ("def living(t):\n    n,c,s,g=inf[t]; x=sorted(ex[t]);","def merge(x):\n    o=[]\n    for a,b in sorted(x):\n        if o and a<=o[-1][1]: o[-1]=(o[-1][0],max(b,o[-1][1]))\n        else: o.append((a,b))\n    return o\ndef living(t):\n    n,c,s,g=inf[t]; x=merge(ex[t]);"),
 ("k=sum(b-a for a,b in ex[t])","k=sum(b-a for a,b in merge(ex[t]))"))
sub("panel.sh",("> bx.tsv\n","> bx.tsv; cp bx.tsv $O/ref/bx.tsv\n"))
sub("targets.py",('not in("exon","CDS")','not in("exon","CDS","stop_codon")'))
