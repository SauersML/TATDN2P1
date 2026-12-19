p="ribo.py"; s=open(p).read()
def r(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a[:60]); s=s.replace(a,b)
i=s.index("hit=C.defaultdict(list)"); j=s.index("off={}")
s=s[:i]+'''import itertools as I
hit={}; start=C.defaultdict(C.Counter);fr=C.defaultdict(C.Counter);sd=C.Counter();gene=C.defaultdict(lambda:C.Counter())
calread=[]; names=set(); groups=0
def rows():
    for l in sys.stdin:
        a=l.rstrip("\\n").split("\\t"); mm=len(a[5].split(",")) if len(a)>5 and a[5] else 0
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
'''+s[j:]
r('need=[r for r,h in hit.items() if any(T[x[0]]["kind"]!="cal" for x in h)]; print("reads to look up everywhere",len(need))','need=list(hit); print("reads to look up everywhere",len(need),flush=True)')
i=s.index("S.run(f"); j=s.index("ownc={}"); s=s[:i]+s[j:]
i=s.index('pl={"hg"'); j=s.index("E=C.defaultdict(list)")
s=s[:i]+'''best=[{x[0]:(3,"") for x in hit[r] if T[x[0]]["kind"]!="cal"} for r in need]; lines=C.Counter()
for k,cap,ref in(("hg",20,G),("hs",20,H),("tx",50,R+"tx.fa")):
    P=S.Popen([R+"scan","need.txt","2",str(cap),ref],stdout=S.PIPE,text=True,bufsize=1<<20)
    for l in P.stdout:
        a=l.split("\\t"); mm=int(a[4]); w=best[int(a[0])]; lines[k]+=1
        for t,(b,_) in w.items():
            if mm>=b: continue
            d=T[t]; c=a[1]; p=int(a[2])
            if k=="hg": own=c==d["c"] and d["lo"]-60<=p<=d["hi"]+60; z="%s:%d"%(c,p)
            elif k=="hs": o=ownc.get(t); own=o and c==o[0] and o[1]<=p<=o[2]; z="hs %s:%d"%(c,p)
            else: c,x,y=J[c]; own=c==d["c"] and x<d["hi"] and y>d["lo"]; z="junction %s:%d"%(c,x)
            if not own: w[t]=(mm,z)
    if P.wait(): sys.exit("scan failed on "+k)
print("places read",dict(lines),flush=True)
'''+s[j:]
r("b,w=elsewhere(i,t);","b,w=best[i][t];")
open(p,"w").write(s)
q="ribo.sh"; s=open(q).read()
i=s.index("zcat r.fa.gz | bowtie"); j=s.index("sleep 1")
s=s[:i]+'''zcat r.fa.gz | bowtie-align-s -p 2 -v 1 -a --suppress 6,7 -f $O/rb/targets - 2> t.log | OMP_NUM_THREADS=$CPUS python3 ribo.py $O $D
cat t.log
'''+s[j:]
open(q,"w").write(s)
