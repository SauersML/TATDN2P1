#!/usr/bin/env python3
"""Pre-registered gnomAD v4.1 chrX constraint calculation (blind-check Part 1).
Usage: python3 gnomad_constraint.py <work_dir> <GRCh38.fa>
"""
import sys,gzip,json,math,collections as C,random
O=sys.argv[1]; G=sys.argv[2]  # path to GRCh38 primary assembly FASTA (.fai alongside)
fai={}
for l in open(G+".fai"):
    a=l.split("\t"); fai[a[0]]=tuple(map(int,a[1:5]))
f=open(G,"rb"); n,off,lb,lw=fai["chrX"]; f.seek(off); X=f.read(n//lb*lw+n%lb).replace(b"\n",b"").decode().upper()
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
co=dict(zip("ACGT","TGCA")); rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA"))
def ctx(p,alt):
    t=X[p-1:p+2]; r=t[1]
    if set(t)-set("ACGT"): return None
    if r in "GA": t=rc(t); r=t[1]; alt=co[alt]
    k=t+">"+alt
    if t[1:]=="CG" and alt=="T":
        d=X[p-100:p+101].count("CG"); k+="_%d"%(0 if d<4 else 1 if d<8 else 2)
    return k
P=[d for d in json.load(open(O+"/ref/panel.json")) if d["chrom"]=="chrX"]
def pois_hi(o,a=.025):
    lo,hi=0,o*3+20
    for _ in range(80):
        m=(lo+hi)/2; s=sum(math.exp(-m+i*math.log(m)-math.lgamma(i+1)) for i in range(o+1)) if m>0 else 1
        if s>a: lo=m
        else: hi=m
    return lo
def pois_lo(o,a=.025):
    if o==0: return 0
    lo,hi=0,o
    for _ in range(80):
        m=(lo+hi)/2; s=1-sum(math.exp(-m+i*math.log(m)-math.lgamma(i+1)) for i in range(o)) if m>0 else 0
        if s<a: lo=m
        else: hi=m
    return lo
def pcum(o,m): return sum(math.exp(-m+i*math.log(m)-math.lgamma(i+1)) for i in range(o+1))
REG=[(int(a),int(b)) for _,a,b in (l.split() for l in open(O+"/gn/regions.bed"))]
for ds in("genomes","exomes"):
    V={};I=C.defaultdict(list);ANp={};filt=C.Counter()
    for l in gzip.open(f"{O}/gn/{ds}.tsv.gz","rt"):
        a=l.rstrip("\n").split("\t"); p=int(a[1])-1; ac=int(a[5]) if a[5]!="." else 0; an=int(a[6]) if a[6]!="." else 0
        ANp[p]=max(an,ANp.get(p,0)); filt[a[4].split(";")[0]]+=1
        if a[4]!="PASS" or ac==0: continue
        r,t=a[2],a[3]
        if len(r)==1 and len(t)==1: V[(p,t)]=a
        else: I[p].append(a)
    mx=sorted(ANp.values())[int(len(ANp)*.95)]; print("=====",ds,"variants",sum(filt.values()),dict(filt),"95th percentile AN",mx)
    good=lambda q:q is not None and q>=.8*mx
    def med(a,b):
        v=sorted(ANp[p] for p in range(a,b) if p in ANp); return v[len(v)//2] if len(v)>=5 else None
    def cls(d):                                        # possible SNVs: (pos, alt, context, class, codon number)
        o=[]
        for i,c in enumerate(d["codons"]):
            q=[X[p] for p in c]; q=q if d["strand"]=="+" else [co.get(x,"N") for x in q]; q="".join(q); aa=CT.get(q)
            if aa is None or aa=="*": continue
            for j in range(3):
                for alt in "ACGT":
                    if alt==q[j]: continue
                    z=CT[q[:j]+alt+q[j+1:]]; k="syn" if z==aa else "stop" if z=="*" else "mis"; g=alt if d["strand"]=="+" else co[alt]; o.append((c[j],g,k,i))
        return o
    fa=lambda a:float(a[7]) if a[7] not in(".","") else 0
    rare=lambda a:fa(a)<1e-3
    seen=C.Counter();pos=C.Counter(); indel=C.Counter(); bpD=0; useD=[]
    for d in P:
        d["med"]=med(d["tstart"],d["tend"]) if d["kind"] in("dead","few","cand") else med(min(x for c in d["codons"] for x in c),max(x for c in d["codons"] for x in c))
        if d["kind"]=="dead" and good(d["med"]): useD.append(d)
    per={}
    for d in useD:
        o=C.Counter();e=C.Counter()
        for p in range(d["tstart"]+1,d["tend"]-1):
            for alt in "ACGT":
                if alt==X[p]: continue
                k=ctx(p,alt)
                if k is None: continue
                e[k]+=1; v=V.get((p,alt)); o[k]+=bool(v and rare(v))
        per[d["name"]]=(o,e); seen.update(o); pos.update(e); bpD+=d["tend"]-d["tstart"]
        for p in range(d["tstart"],d["tend"]):
            for a in I.get(p,[]):
                if rare(a): indel["fs" if (len(a[3])-len(a[2]))%3 else "in"]+=1
    if not useD: print("no dead copies covered"); 
    if useD: print("dead copies used",len(useD),"bp",bpD,"possible SNVs",sum(pos.values()),"seen",sum(seen.values()),"share",round(sum(seen.values())/sum(pos.values()),4),"rare indels",dict(indel),"frameshift per bp",round(indel["fs"]/bpD,5))
    rate={k:(seen[k]+.5)/(pos[k]+1) for k in pos}
    if ds=="exomes":                                   # off-target copies aren't covered: silent sites of living genes give the table instead
        s2=C.Counter();p2=C.Counter()
        for d in P:
            if d["kind"]!="living" or not good(d["med"]): continue
            for p,g,k,i in cls(d):
                x=ctx(p,g)
                if k=="syn" and x and p in range(1,n): p2[x]+=1; v=V.get((p,g)); s2[x]+=bool(v and rare(v))
        rs={k:(s2[k]+.5)/(p2[k]+1) for k in p2}; print("exomes: rates from silent sites of living genes",sum(p2.values()),sum(s2.values())); rate=rs
    def stat(d,loo=True,scale=1):
        R=rate
        if loo and d["name"] in per and ds=="genomes": o,e=per[d["name"]]; R={k:(seen[k]-o[k]+.5)/(pos[k]-e[k]+1) for k in pos}
        E=C.Counter();Q=C.Counter();common=[]
        for p,g,k,i in cls(d):
            x=ctx(p,g)
            if x is None or x not in R: continue
            E[k]+=R[x]*scale; v=V.get((p,g))
            if v and rare(v): Q[k]+=1
            if v and k=="stop": common.append((fa(v),p+1,v[2]+">"+v[3],i+1,"stop",v[5],v[8],v[10],v[13],v[14]))
        L=3*len(d["codons"]); inC={x for c in d["codons"] for x in c}
        if ds=="genomes" or indel["fs"]: E["fs"]=L*indel["fs"]/bpD*scale; E["inf"]=L*indel["in"]/bpD*scale
        for p in range(min(inC)-1,max(inC)+1):
            for a in I.get(p,[]):
                q=[p+z+1 for z in range(max(1,len(a[2])-1))]
                if not any(z in inC for z in q): continue
                k="fs" if (len(a[3])-len(a[2]))%3 else "inf"
                if rare(a): Q[k]+=1
                if k=="fs": common.append((fa(a),p+1,a[2][:12]+">"+a[3][:12],0,"fs",a[5],a[8],a[10],a[13],a[14]))
        return E,Q,sorted(common,reverse=True)
    def line(nm,E,Q,ks):
        o=sum(Q[k] for k in ks); e=sum(E[k] for k in ks)
        return "%s %d/%.1f=%.2f [%.2f-%.2f]"%(nm,o,e,o/e if e else 9,pois_lo(o)/e if e else 0,pois_hi(o)/e if e else 9),o,e
    cand=P[0]; assert cand["name"]=="TATDN2P1"; print("candidate median AN",cand["med"],"of",mx)
    if ds=="genomes" or good(cand["med"]):
        gg=[p for p in range(44233000,44337000) if not(cand["tstart"]-500<=p<cand["tend"]+500)]; o=e=0
        for p in gg:
            for alt in "ACGT":
                if alt!=X[p]:
                    x=ctx(p,alt)
                    if x: e+=rate[x]; v=V.get((p,alt)); o+=bool(v and rare(v))
        loc=o/e; print("noncoding neighbors +-50 kb: seen",o,"expected",round(e),"factor",round(loc,3))
        if ds=="exomes": loc=1
        for sc,nm in((1,"plain"),(loc,"local factor")):
            E,Q,cm=stat(cand,scale=sc); print(nm," | ".join(line(a,E,Q,k)[0] for a,k in(("syn",["syn"]),("mis",["mis"]),("stop",["stop"]),("fs",["fs"]),("inframe",["inf"]),("LoF",["stop","fs"]))))
        o=Q["stop"]+Q["fs"]; print("p(LoF this few | dead) =",pcum(o,E["stop"]+E["fs"]))
        for c in cm[:25]: print("  LoF",c)
        for th in(0,1e-5,1e-4,1e-3):                  # men and women, silent against LoF
            z=C.Counter()
            for p,g,k,i in cls(cand):
                v=V.get((p,g))
                if v and fa(v)<1e-2 and fa(v)>=th: z[k+" XX"]+=int(v[8]); z[k+" XY"]+=int(v[10]); z[k]+=1
            for c in cm:
                if c[4]=="fs" and 1e-2>c[0]>=th: z["fs XX"]+=int(c[6]); z["fs XY"]+=int(c[7]); z["fs"]+=1
            print("  AF>=",th,dict(z))
    res=[]
    for d in P:
        if d["kind"] not in("living","dead","known","few","cand") or not good(d["med"]) or not d["codons"]: continue
        E,Q,cm=stat(d); o=Q["stop"]+Q["fs"]; e=E["stop"]+E["fs"]
        res.append(dict(name=d["name"],kind=d["kind"],single=d["single"],set200=d.get("set200"),cod=len(d["codons"]),syn=(Q["syn"],E["syn"]),mis=(Q["mis"],E["mis"]),lof=(o,e),stop=(Q["stop"],E["stop"]),fs=(Q["fs"],E["fs"]),top=cm[0][0] if cm else 0,ident=d.get("ident")))
    json.dump(res,open(f"{O}/gn/{ds}.res.json","w")); c0=next((r for r in res if r["kind"]=="cand"),None)
    for kd in("dead","living","known","few"):
        q=[r for r in res if r["kind"]==kd]
        if not q: continue
        g=lambda k:"%s %d/%.0f=%.2f"%(k,sum(r[k][0] for r in q),sum(r[k][1] for r in q),sum(r[k][0] for r in q)/max(.1,sum(r[k][1] for r in q)))
        w=[r for r in q if r["lof"][1]>=8]; yes=[r for r in w if r["lof"][0]/r["lof"][1]<=.5 and pois_hi(r["lof"][0])/r["lof"][1]<.8 and pcum(r["lof"][0],r["lof"][1])<1e-3 and r["top"]<=.01]
        s=sorted(r["lof"][0]/r["lof"][1] for r in w); print(kd,len(q),g("syn"),g("mis"),g("stop"),g("fs"),g("lof"),"; with >=8 LoF expected",len(w),"pass YES",len(yes),"; single exon",sum(r["single"] for r in w),"pass",sum(r["single"] for r in yes),"; O/E quantiles 5,25,50,75,95 %",[round(s[int(len(s)*x)],2) for x in(.05,.25,.5,.75,.95)] if s else None)
        if kd=="dead": print("  dead that pass:",[(r["name"],r["lof"][0],round(r["lof"][1],1)) for r in yes])
        if kd=="known": print("  ",[(r["name"],r["lof"][0],round(r["lof"][1],1),r["top"]) for r in q])
        if c0: x=c0["lof"][0]/c0["lof"][1]; print("  share of",kd,"with O/E at or under the candidate's",round(sum(t<=x for t in s)/max(1,len(s)),3))
