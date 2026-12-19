import sys,subprocess as S,collections as C
O=sys.argv[1]; R=O+"/rb/"; H="${MSI_HOME}/bio/bchrom/ref/chm13v2.0.fa"; Q=[]; sp=C.defaultdict(int)
T={}
for l in open(R+"targets.tsv"):
    a=l.rstrip("\n").split("\t")
    if a[1]!="cal": T[a[0]]=[a[2],a[3],[tuple(map(int,y.split("-"))) for y in a[4].split(",")]]
G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"; fai={}
for l in open(G+".fai"):
    a=l.split("\t"); fai[a[0]]=tuple(map(int,a[1:5]))
f=open(G,"rb")
def fetch(c,s,e):
    n,off,lb,lw=fai[c]; f.seek(off+s//lb*lw+s%lb); return f.read(off+(e//lb)*lw+e%lb-(off+s//lb*lw+s%lb)).replace(b"\n",b"").decode().upper()
for t,(c,s,x) in T.items():
    sp[t]=max(b for a,b in x)-min(a for a,b in x)
    for a,b in x:
        for p in range(a+5,b-55,150):
            q=fetch(c,p,p+50)
            if "N" not in q: Q.append((t,q))
open("o.txt","w").write("".join(q+"\n" for t,q in Q)); print("probes",len(Q),"targets",len(T))
S.run(f"{R}scan o.txt 2 30 {H} > o.tsv",shell=True,check=True); V=C.defaultdict(list)
for l in open("o.tsv"):
    a=l.rstrip("\n").split("\t"); V[Q[int(a[0])][0]].append((a[1],int(a[2]),3-int(a[4])))
w=open(R+"own.part","w"); no=[]
for t in T:
    v=sorted(V[t]); W=int(sp[t]*1.3)+5000; best=(0,)
    for i,(c,p,_) in enumerate(v):
        s=0
        for x in v[i:]:
            if x[0]!=c or x[1]>p+W: break
            s+=x[2]; e=x[1]
        if s>best[0]: best=(s,c,p,e)
    if best[0]: w.write("%s\t%s\t%d\t%d\t%d\n"%(t,best[1],best[2]-400,best[3]+450,best[0]))
    else: no.append(t)
w.close(); import os; os.rename(R+"own.part",R+"own.tsv"); print("no place in CHM13",len(no),no[:30])
for l in open(R+"own.tsv"):
    if l.startswith("TATDN2"): print(l.strip())
