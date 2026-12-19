import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/"); s=open(d+"cml.py").read()
def r(a,b):
    global s
    assert s.count(a)==1,(a,s.count(a)); s=s.replace(a,b)
r('tree="((%s,%s),%s);"%(x','tree="(%s,%s,%s);"%(x')
r('    t=prune(parse(TREE),set(use))\n','    t=prune(parse(TREE),set(use))\n    if s0!="comb" and len(t[1])==2:\n        a,b=t[1] if t[1][0][1] else t[1][::-1]; t=["",a[1]+[b],0]\n')
r('    if s0!="comb" and len(t[1])==2:                      # unrooted\n        pass\n','')
open(d+"cml.py","w").write(s)
L="""xw_free XW none 0
xw_one XW none 1
x_free X none 0
s_free SW none 0
s_one SW none 1
sa_free S none 0
s_hum SW hum 0
s_hum1 SW hum 1
s_hom SW hom 0
s_hom1 SW hom 1
s_ape SW ape 0
s_ape1 SW ape 1
comb_c combW crown 0
comb_c1 combW crown 1
comb_s combW stem 0
comb_s1 combW stem 1""".split("\n")
for i in range(2): open(d+"runs%d.lst"%(i+1),"w").write("\n".join(L[:12] if i==0 else L[12:])+"\n")
