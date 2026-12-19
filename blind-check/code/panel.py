import sys,re,gzip,json,random,collections as C
step,G,T,M,O=sys.argv[1:6]
fai={}
for l in open(G+".fai"):
    a=l.split("\t"); fai[a[0]]=tuple(map(int,a[1:5]))
f=open(G,"rb")
def fetch(c,s,e):
    n,off,lb,lw=fai[c]; f.seek(off+s//lb*lw+s%lb); return f.read(off+(e//lb)*lw+e%lb-(off+s//lb*lw+s%lb)).replace(b"\n",b"").decode().upper()
rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
at=lambda k,s:(re.search(k+' "([^"]+)"',s) or [0,""])[1]
MAIN={"chr%s"%i for i in list(range(1,23))+["X"]}
par=lambda c,p:c=="chrX" and (p<2781480 or p>155701382)
def codex():
    D=C.defaultdict(list)
    for l in gzip.open(T,"rt"):
        a=l.split("\t",8)
        if len(a)>8 and a[2]=="CDS" and 'gene_type "protein_coding"' in a[8]: D[a[0]].append((int(a[3])-1,int(a[4])))
    for c in D: D[c].sort()
    return D
if step=="prep":
    cds=codex(); P=[]
    for l in gzip.open(T,"rt"):
        a=l.rstrip("\n").split("\t")
        if len(a)<9 or a[2]!="gene" or a[0] not in MAIN: continue
        if at("gene_type",a[8]) not in("processed_pseudogene","transcribed_processed_pseudogene"): continue
        s,e=int(a[3])-1,int(a[4])
        if e-s<300 or e-s>12000 or par(a[0],s): continue
        if any(x<e and y>s for x,y in cds[a[0]]): continue
        P.append((at("gene_id",a[8]).split(".")[0],at("gene_name",a[8]),a[0],s,e,a[6]))
    random.seed(1); X=[p for p in P if p[2]=="chrX"]; A=[p for p in P if p[2]!="chrX"]; random.shuffle(A)
    print("processed pseudogenes >=300 nt without coding exon: chrX",len(X),"autosomes",len(A)); A=A[:900]
    w=open("ps.fa","w")
    for i,n,c,s,e,st in X+A:
        q=fetch(c,s,e); w.write(">%s|%s|%s|%d|%d|%s\n%s\n"%(i,n,c,s,e,st,q if st=="+" else rc(q)))
    sys.exit()
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
names={};ex=C.defaultdict(list);tx=C.defaultdict(list);inf={}
for l in gzip.open(M,"rt"):
    a=l.rstrip("\n").split("\t")
    if len(a)<9 or "MANE_Select" not in a[8]: continue
    t=at("transcript_id",a[8])
    if a[2]=="stop_codon": ex[t].append((int(a[3])-1,int(a[4])))
    if a[2]=="CDS": ex[t].append((int(a[3])-1,int(a[4]))); names[at("protein_id",a[8])]=(at("gene_name",a[8]),t)
    if a[2]=="exon": tx[t].append((int(a[3])-1,int(a[4]))); inf[t]=(at("gene_name",a[8]),a[0],a[6],at("gene_id",a[8]).split(".")[0])
def merge(x):
    o=[]
    for a,b in sorted(x):
        if o and a<=o[-1][1]: o[-1]=(o[-1][0],max(b,o[-1][1]))
        else: o.append((a,b))
    return o
def living(t):
    n,c,s,g=inf[t]; x=merge(ex[t]); p=[i for a,b in x for i in range(a,b)]
    if s=="-": p=p[::-1]
    q="".join(fetch(c,a,b) for a,b in x); q=rc(q) if s=="-" else q
    cod=[p[i:i+3] for i in range(0,len(p)//3*3,3)]; aa="".join(CT.get(q[i:i+3],"X") for i in range(0,len(p)//3*3,3))
    return dict(name=n,gene=g,tx=t,kind="living",chrom=c,strand=s,single=len(x)==1,exons=len(tx[t]),codons=cod,aa=aa,nt=len(p),tstart=min(a for a,b in tx[t]),tend=max(b for a,b in tx[t]))
L=[]
for t in ex:
    n,c,s,g=inf[t]
    if c=="chrX" and not par(c,min(ex[t])[0]):
        k=sum(b-a for a,b in merge(ex[t]))
        if 600<=k<=6000 and k%3==0: L.append(living(t))
L=[d for d in L if d["aa"].endswith("*") and "*" not in d["aa"][:-1]]
L.sort(key=lambda d:d["name"]); random.seed(1); S=random.sample(L,200)
sx=[d for d in L if d["single"]]
print("living chrX genes 600-6000 nt",len(L),"single coding exon",len(sx),"; drawn",len(S),"of them single",sum(d["single"] for d in S))
H=C.defaultdict(lambda:C.defaultdict(list))
for l in open("bx.tsv"):
    a=l.rstrip("\n").split("\t"); H[a[0]][a[1]].append(a)
D=[];cnt=C.Counter()
for q,h in H.items():
    i,n,c,s,e,st=q.split("|"); s=int(s);e=int(e)
    best=max(h,key=lambda t:sum(float(a[9]) for a in h[t]) if len(h[t])<30 else 0); hs=sorted(h[best],key=lambda a:-float(a[9])); keep=[]
    for a in hs:
        qs,qe,ss,se=map(int,a[4:8])
        if all((qs>k[1]-10 and ss>k[3]-8) or (qe<k[0]+10 and se<k[2]+8) for k in keep): keep.append((qs,qe,ss,se,a))
    keep.sort(); cod=[];aa=[];br=0;last=None;res=0;ident=0;used=0
    for qs,qe,ss,se,a in keep:
        fr=qs%3
        if last is not None and fr!=last: br+=1
        last=fr; p=qs-1
        for x,y in zip(a[10],a[11]):
            if x=="-": continue
            if p>=used:
                g=[s+p,s+p+1,s+p+2] if st=="+" else [e-1-p,e-2-p,e-3-p]; cod.append(g); aa.append(x)
                if x=="*": br+=1
                if y!="-": res+=1; ident+=x==y
                used=p+3
            p+=3
    pn=names.get(best,(best,""))[0]
    if res<100: cnt["short"]+=1; continue
    d=dict(name=n,gene=i,kind="dead",chrom=c,strand=st,single=True,codons=cod,aa="".join(aa),nt=3*len(cod),parent=pn,ident=round(ident/res,3),breaks=br,pcov=round(res/int(keep[0][4][8]),3),tstart=s,tend=e)
    cnt["ok" if br>=2 else "0-1 breaks"]+=1; D.append(d)
print(dict(cnt))
dx=[d for d in D if d["breaks"]>=2 and d["chrom"]=="chrX"]; da=[d for d in D if d["breaks"]>=2 and d["chrom"]!="chrX"]; few=[d for d in D if d["breaks"]<2 and d["chrom"]=="chrX"]
random.seed(1); random.shuffle(dx); random.shuffle(da)
for k,d in enumerate(dx): d["set200"]=k<200
for k,d in enumerate(da): d["set200"]=k<max(0,200-len(dx))
print("dead chrX",len(dx),"codons",sum(len(d["codons"]) for d in dx),"dead autosomes",len(da),"chrX with 0-1 breaks",len(few))
q=fetch("chrX",44284287,44286246); aa="".join(CT[q[i:i+3]] for i in range(0,1959,3)); assert aa[0]=="M" and aa.index("*")==652
cand=dict(name="TATDN2P1",gene="ENSG00000198414",kind="cand",chrom="chrX",strand="+",single=True,codons=[[i,i+1,i+2] for i in range(44284287,44286246,3)],aa=aa,nt=1959,tstart=44283915,tend=44286246)
extra=[]
for t in inf:
    if inf[t][0] in("TATDN2","UBE2L5","TAF1L","PABPC3","USP26","TKTL1","PGK2","PDHA2","CETN1","TAF7L"): d=living(t); d["kind"]="known"; extra.append(d)
for d in few: d["kind"]="few"
def rec(n,c,s,e,st,g):
    return dict(name=n,gene=g,kind="copy",chrom=c,strand=st,tstart=s,tend=e,codons=[],aa="",nt=0,single=True)
extra+= [rec("TATDN2P3","chr13",23243519,23247184,"+","ENSG00000235205"),rec("TATDN2P2","chr6",158609705,158621636,"-","ENSG00000218226")]
P=[cand]+S+dx+da[:400]+few+extra
json.dump(P,open(O+"/panel.json","w")); json.dump(sx,open(O+"/single.json","w"))
print("panel",C.Counter(d["kind"] for d in P)); print("extra",[d["name"] for d in extra]); print("few breaks chrX:",[(d["name"],d["ident"],d["breaks"],len(d["codons"]),d["pcov"]) for d in few if len(d["codons"])>=200])
idn=sorted(d["ident"] for d in dx); print("dead chrX identity quartiles",idn[len(idn)//4],idn[len(idn)//2],idn[3*len(idn)//4])
