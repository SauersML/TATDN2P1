# the two peptides: every spectrum with their mass, its fragment ions; similar human proteins; the translated genome
import sys,gzip,re,os,glob,base64,zlib,struct,json,collections as C,multiprocessing as MP
O=sys.argv[1]; mode=sys.argv[2]; PEP=["IIVETDAPFFLPR","EADEDLLHILK"]
M=dict(G=57.02146,A=71.03711,S=87.03203,P=97.05276,V=99.06841,T=101.04768,C=160.03065,L=113.08406,I=113.08406,N=114.04293,D=115.02694,Q=128.05858,K=128.09496,E=129.04259,M=131.04049,H=137.05891,F=147.06841,R=156.10111,Y=163.06333,W=186.07931)
mass=lambda p:sum(M[x] for x in p)+18.010565
def frag(p):
    o={};a=0
    for i in range(len(p)-1): a+=M[p[i]]; o["b%d"%(i+1)]=a+1.007276
    a=18.010565
    for i in range(len(p)-1): a+=M[p[-1-i]]; o["y%d"%(i+1)]=a+1.007276
    return o
FR={p:frag(p) for p in PEP}; TG=[(p,z,(mass(p)+z*1.007276)/z) for p in PEP for z in(2,3)]
def arr(t,z,b): d=base64.b64decode(b); d=zlib.decompress(d) if z else d; return struct.unpack("<%d%s"%(len(d)//(8 if t==64 else 4),"d" if t==64 else "f"),d)
def score(p,mz,it):
    top=max(it) if it else 1; pk=[(m,i/top) for m,i in zip(mz,it) if i>0]; hit={}
    for n,x in FR[p].items():
        for z in(1,2):
            y=(x+(z-1)*1.007276)/z
            if z==2 and int(n[1:])<6: continue
            c=[(i,abs(m-y)/y*1e6) for m,i in pk if abs(m-y)<=y*20e-6]
            if c: k=n+("+" if z==2 else ""); hit[k]=max(c)
    big=sorted(pk,key=lambda x:-x[1])[:20]; al=[(x+(z-1)*1.007276)/z for x in FR[p].values() for z in(1,2)]+[x-w for x in FR[p].values() for w in(18.0106,17.0265,27.9949)]+[(mass(p)+z*1.007276-w)/z for z in(1,2,3) for w in(0,18.0106,17.0265)]
    ex=sum(any(abs(m-y)<=y*20e-6 for y in al) for m,_ in big); return hit,ex,len(big)
def run(f):
    out=[];n=0;end=False;cur=None
    try:
        for l in gzip.open(f,"rt"):
            if "<spectrum " in l: cur=dict(id=re.search(r'id="([^"]*)"',l).group(1).split()[-1],rt=None,mz=None,z=None,a=[],t=32,c=False); n+=1; continue
            if "</mzML>" in l: end=True
            if cur is None: continue
            if 'accession="MS:1000016"' in l: cur["rt"]=float(re.search(r'value="([^"]*)"',l).group(1))
            elif 'accession="MS:1000744"' in l: cur["mz"]=float(re.search(r'value="([^"]*)"',l).group(1))
            elif 'accession="MS:1000041"' in l: cur["z"]=int(re.search(r'value="([^"]*)"',l).group(1))
            elif 'accession="MS:1000523"' in l: cur["t"]=64
            elif 'accession="MS:1000521"' in l: cur["t"]=32
            elif 'accession="MS:1000574"' in l: cur["c"]=True
            elif 'accession="MS:1000576"' in l: cur["c"]=False
            elif "<binary>" in l and cur["mz"]:
                if not any(abs(cur["mz"]-k/z*1.00336-m)<=m*10e-6 for p,z,m in TG for k in(0,1)): cur=None; continue
                cur["a"].append((cur["t"],cur["c"],re.search(r"<binary>(.*?)</binary>",l,re.S).group(1)))
            elif "</spectrum>" in l:
                if cur["mz"] and len(cur["a"])==2:
                    mz,it=(arr(*x) for x in cur["a"])
                    for p,z,m in TG:
                        for k in(0,1):
                            if abs(cur["mz"]-k/z*1.00336-m)<=m*10e-6 and cur["z"] in(None,0,z):
                                h,ex,b=score(p,mz,it); out.append((p,z,k,round((cur["mz"]-k/z*1.00336-m)/m*1e6,1),cur["id"],cur["rt"],h,ex,b))
                cur=None
    except Exception as e: return f,n,"not readable: "+repr(e)[:80],[]
    return f,n,None if end else "no end",out
if mode=="near":
    db={};
    for l in open("db.fa"):
        if l[0]==">": h=l[1:].strip()
        else: db[h]=l.strip()
    for p in PEP:
        q=p.replace("I","L"); k=len(q); best=C.defaultdict(set)
        for h,s in db.items():
            if h.startswith("PS_cand"): continue
            t=s.replace("I","L")
            for i in range(len(t)-k+1):
                d=0
                for x,y in zip(q,t[i:i+k]):
                    if x!=y:
                        d+=1
                        if d>3: break
                if d<=3: best[(d,s[i:i+k],round(mass(s[i:i+k])-mass(p),3))].add(h.split("_ENST")[0])
        print("==",p,"mass",round(mass(p),4),"similar in human proteins (up to 3 differences):",[(x,sorted(v)[:5]) for x,v in sorted(best.items())[:8]])
        orf=db["PS_cand_TATDN2P1_0"]; print("   in the candidate at residue",orf.find(p)+1,"of",len(orf),"residue before",orf[orf.find(p)-1])
    deg=dict(F="TT[CT]",L="(?:AT[ACT]|CT[ACGT]|TT[AG])",I="(?:AT[ACT]|CT[ACGT]|TT[AG])",V="GT[ACGT]",E="GA[AG]",T="AC[ACGT]",D="GA[CT]",A="GC[ACGT]",P="CC[ACGT]",R="(?:CG[ACGT]|AG[AG])",H="CA[CT]",K="AA[AG]")
    rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
    for g in("${MSI_HOME}/bio/transsplice/ref/GRCh38.fa","${MSI_HOME}/bio/bchrom/ref/chm13v2.0.fa"):
        r={p:re.compile("".join(deg[x] for x in p)) for p in PEP}; res=[];nm=None;s=[]
        def do():
            q="".join(s)
            for st,w in(("+",q),("-",rc(q))):
                for p,x in r.items(): res.extend((p,nm,(m.start()+1 if st=="+" else len(q)-m.end()+1),st) for m in x.finditer(w))
        for l in open(g):
            if l[0]==">":
                if nm: do()
                nm=l[1:].split()[0]; s=[]
            else: s.append(l.strip().upper())
        do(); print("genome",g.split("/")[-1],"places that encode a peptide (I = L)",res,flush=True)
else:
    a,b=map(int,mode.split("/")); base="${MSI_SCRATCH}/newgenes/l10a/mzml/"; T=sorted(glob.glob(base+"P1/WANG19_*")+glob.glob(base+"P2/WANG19_*")); te=[t for t in T if t.endswith("WANG19_01280")]; ot=[t for t in T if t not in te]
    use=te if b==1 else [t for i,t in enumerate(ot) if i%(b-1)==a]
    F=[f for t in use for f in sorted(glob.glob(t+"/*.mzML.gz"))]; print("samples",len(use),"runs",len(F),flush=True); tot=C.Counter()
    with MP.Pool(int(os.environ.get("CPUS","4"))) as pool:
        for f,n,bad,o in pool.imap_unordered(run,F):
            t=f.split("/")[-2]; tot[(t,"runs")]+=not bad; tot[(t,"spectra")]+=n
            if bad: tot[(t,"unreadable")]+=1; print("UNREADABLE",os.path.basename(f),bad,flush=True); continue
            for p,z,k,ppm,i,rt,h,ex,big in o:
                y=[x for x in h if x[0]=="y" and x[-1]!="+"]; bb=[x for x in h if x[0]=="b" and x[-1]!="+"]; tot[(t,p,"same mass")]+=1; good=len(y)>=5 and len(y)+len(bb)>=7 and ex>=8
                if good: tot[(t,p,"identified")]+=1
                if good or len(y)>=5: print("HIT" if good else "weak",t,os.path.basename(f)[:26],i,"rt",rt and round(rt,2),p,"z",z,"iso",k,"ppm",ppm,"y",sorted(int(x[1:]) for x in y),"b",sorted(int(x[1:]) for x in bb),"of the 20 strongest peaks explained",ex,"/",big,flush=True)
    for t in sorted({k[0] for k in tot}): print("SAMPLE",t,"runs",tot[(t,"runs")],"unreadable",tot[(t,"unreadable")],"spectra",tot[(t,"spectra")],{p:(tot[(t,p,"same mass")],tot[(t,p,"identified")]) for p in PEP})
