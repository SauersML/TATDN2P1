import time,sys,os,json,gzip,subprocess as S,collections as C
O,D=sys.argv[1:3]; R=O+"/rb/"
G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"; H="${MSI_HOME}/bio/bchrom/ref/chm13v2.0.fa"
rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN")); cnt=lambda q:int(q.rsplit("_",1)[1])
T={}
for l in open(R+"targets.tsv"):
    a=l.rstrip("\n").split("\t"); x=[tuple(map(int,y.split("-"))) for y in a[4].split(",")]; T[a[0]]=dict(kind=a[1],c=a[2],s=a[3],lo=min(y[0] for y in x),hi=max(y[1] for y in x),L=int(a[5]),u=int(a[6]),v=int(a[7]))
import itertools as I
hit={}; start=C.defaultdict(C.Counter);fr=C.defaultdict(C.Counter);sd=C.Counter();gene=C.defaultdict(lambda:C.Counter())
calread=[]; names=set(); groups=0
def rows():
    for l in sys.stdin:
        a=l.rstrip("\n").split("\t"); mm=len(a[5].split(",")) if len(a)>5 and a[5] else 0
        yield a[0],a[2],a[1],int(a[3]),mm,(a[4] if a[1]=="+" else rc(a[4]))
for r,g in I.groupby(rows(),key=lambda x:x[0]):
    h=[x[1:] for x in g]; groups+=1; num=int(r.split("_")[0]); assert num not in names,"alignments of one read are not together"; names.add(num)
    if any(T[x[0]]["kind"]!="cal" for x in h): hit[r]=h
    if len(h)>1 or T[h[0][0]]["kind"] not in("cal","living","known"): continue
    t,s,p,mm,q=h[0]; k=len(q); n=cnt(r); sd[s]+=n
    if s=="-": continue
    d=T[t]; u,v=d["u"],d["v"]
    if -25<=p-u<=5: start[k][u-p]+=1
    if u+30<=p<v-45: fr[k][(p-u)%3]+=n
    calread.append((sys.intern(t),p,k,n))
del names
print("unique reads with a target",groups,flush=True)
off={}
for k in range(26,35):
    o=max(range(9,17),key=lambda x:start[k][x]); f=sum(fr[k].values()); b=max(range(3),key=lambda x:fr[k][x]); cand=sorted([x for x in(o,o-1,o+1) if (b+x)%3==0],key=lambda x:abs(x-o)); off[k]=cand[0]
    print("len",k,"n",f,"start peak",o,[start[k][x] for x in range(9,17)],"body",[round(fr[k][x]/max(1,f),3) for x in range(3)],"offset",off[k])
print("strands of single-gene reads",dict(sd))
for t,p,k,n in calread:
    d=T[t]; x=p+off[k]-d["u"]
    if 0<=x<d["v"]-d["u"]: gene[t]["f%d"%(x%3)]+=n; gene[t]["pos"]+=1
    elif x>=d["v"]-d["u"]: gene[t]["utr3"]+=n
    else: gene[t]["utr5"]+=n
need=list(hit); print("reads to look up everywhere",len(need),flush=True)
open("need.txt","w").write("".join(hit[r][0][4]+"\n" for r in need))
ownc={}
for l in open(R+"own.tsv"):
    a=l.split("\t"); ownc[a[0]]=(a[1],int(a[2]),int(a[3]))
J={}
for l in open(R+"tx.tsv"):
    a=l.rstrip("\n").split("\t"); J[a[0]]=(a[1],int(a[3]),int(a[4]))
best=[{x[0]:(3,"") for x in hit[r] if T[x[0]]["kind"]!="cal"} for r in need]; lines=C.Counter()
for k,cap,ref in(("hg",20,G),("hs",20,H),("tx",50,R+"tx.fa")):
    P=S.Popen(["./scan","need.txt","2",str(cap),ref],stdout=S.PIPE,text=True,bufsize=1<<20)
    for l in P.stdout:
        a=l.split("\t"); mm=int(a[4]); w=best[int(a[0])]; lines[k]+=1
        for t,(b,_) in w.items():
            if mm>=b: continue
            d=T[t]; c=a[1]; p=int(a[2])
            if k=="hg": own=c==d["c"] and d["lo"]-60<=p<=d["hi"]+60; z="%s:%d"%(c,p)
            elif k=="hs": o=ownc.get(t); own=o and c==o[0] and o[1]<=p<=o[2]; z="hs %s:%d"%(c,p)
            else: c,x,y=J[c]; own=c==d["c"] and x<d["hi"] and y>d["lo"]; z="junction %s:%d"%(c,x)
            if not own: w[t]=(mm,z)
    if P.wait(): sys.exit("scan failed on "+k)
    print(k,"done",time.strftime("%H:%M:%S"),flush=True)
print("places read",dict(lines),flush=True)
E=C.defaultdict(list); seen=C.Counter()
for i,r in enumerate(need):
    for t,s,p,mm,q in hit[r]:
        if T[t]["kind"]=="cal": continue
        b,w=best[i][t]; cl="strict" if b>=mm+2 else "loose" if b>mm else "shared"
        E[t].append((p,len(q),cnt(r),mm,b,cl,s,off[len(q)],q if t.startswith("TATDN2") else "",w)); seen[(T[t]["kind"],cl)]+=cnt(r)
print({"%s %s"%k:v for k,v in sorted(seen.items())})
out=dict(donor=D,off=off,genes={t:dict(g) for t,g in gene.items()},E=E,total=sum(x[3] for x in calread))
json.dump(out,gzip.open(R+D+".json.gz.part","wt")); os.rename(R+D+".json.gz.part",R+D+".json.gz")
for t in("TATDN2P1","TATDN2P3","TATDN2P2","TATDN2"):
    k=C.Counter()
    for e in E.get(t,[]): k[(e[5],e[6])]+=e[2]
    print(t,{" ".join(a):b for a,b in k.items()})
