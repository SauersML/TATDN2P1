import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/")
s=open(d+"evoana.py").read()
def r(a,b):
    global s
    assert s.count(a)==1,(a,s.count(a)); s=s.replace(a,b)
r("    for a,b in bl:\n        for k in range(b-a): base[a+k if s0>0 else b-1-k]=o+k\n        o+=b-a\n","    for z,(a,b) in enumerate(bl):\n        for k in range(b-a): base[a+k if s0>0 else b-1-k]=(z,k)\n")
r("    b0=base[cod[0][0]]\n","    first={}\n")
r("        h=base[c[0]]-b0-3*i; off=(h+Df[c[1]])%3\n","        z,k=base[c[0]]; k0,i0=first.setdefault(z,(k,i)); h=k-k0-3*(i-i0) if d['kind'] in('dead','few') else 0; off=(h+Df[c[1]])%3\n")
r("        import re\n        for s,o","        for s,o"); r("import sys,gzip","import re,itertools,sys,gzip"); r("        import itertools\n","")
open(d+"evoana.py","w").write(s)
