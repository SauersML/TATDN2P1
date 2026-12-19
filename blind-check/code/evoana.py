import re,itertools,sys,gzip,json,os,glob,math,collections as C
O=sys.argv[1]; F=60
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
P=[d for d in json.load(open(O+"/ref/panel.json")) if d["chrom"]=="chrX"]; have={d["name"] for d in P}
for d in json.load(open(O+"/ref/single.json")):
    if d["name"] not in have: d["kind"]="single"; P.append(d)
ORD="Pan_troglodytes Pan_paniscus Gorilla_gorilla_gorilla Pongo_abelii Pongo_pygmaeus Symphalangus_syndactylus Nomascus_leucogenys Macaca_mulatta Macaca_nemestrina Papio_anubis Chlorocebus_sabaeus Piliocolobus_tephrosceles Callithrix_jacchus Saimiri_boliviensis Aotus_nancymaae Microcebus_murinus Lemur_catta Nycticebus_coucang Cynocephalus_volans Oryctolagus_cuniculus Mus_musculus Rattus_norvegicus Castor_canadensis Marmota_flaviventris Canis_lupus_familiaris Felis_catus Equus_caballus Bos_taurus Sus_scrofa Hippopotamus_amphibius_kiboko Rhinolophus_ferrumequinum Phyllostomus_discolor Manis_pentadactyla Erinaceus_europaeus Loxodonta_africana Dasypus_novemcinctus Choloepus_didactylus Monodelphis_domestica".split()
SP=[s for s in ORD if os.path.exists(f"{O}/evo/{s}.json.gz")]; E={s:json.load(gzip.open(f"{O}/evo/{s}.json.gz","rt")) for s in SP}
co=str.maketrans("ACGT","TGCA")
def blocks(d):
    g=sorted(x for c in d["codons"] for x in c); a=g[0]; bl=[]
    for x,y in zip(g,g[1:]+[10**12]):
        if y-x>60: bl.append((a,x+1)); a=y
    return bl if d["strand"]=="+" else bl[::-1]
def look(d,r):
    """target base and running length difference at each coding position of the element"""
    T={};H={};Df={};diff=0;ev=[]
    for (a,b),z in zip(blocks(d),r["blocks"]):
        if z is None: ev.append(("miss",b-a)); continue
        q,t,_=z; p=-F; L=b-a; i=0
        for x,y in zip(q,t):
            inside=0<=p<L
            if x=="-":
                if 0<p<L: diff+=1
                continue
            if inside:
                g=a+p if d["strand"]=="+" else b-1-p
                if y=="-": diff-=1
                T[g]=y;H[g]=x;Df[g]=diff
            p+=1
        for s,o in((q,"ins"),(t,"del")):
            for m in re.finditer("-+",s):
                k=len(q[:m.start()].replace("-",""))-F
                if 0<k<L: ev.append((o,len(m.group()),k))
    return T,H,Df,ev
def judge(d,r):
    T,H,Df,ev=look(d,r); n=len(d["codons"]); s0=1 if d["strand"]=="+" else -1; cod=d["codons"]; bl=blocks(d); base={}
    o=0
    for z,(a,b) in enumerate(bl):
        for k in range(b-a): base[a+k if s0>0 else b-1-k]=(z,k)
    st=[];oof=0;al=0;prev=None
    first={}
    for i,c in enumerate(cod):
        if c[0] not in T or c[2] not in T: continue
        tc="".join(T[x] for x in c)
        z,k=base[c[0]]; k0,i0=first.setdefault(z,(k,i)); h=k-k0-3*(i-i0) if d['kind'] in('dead','few') else 0; off=(h+Df[c[1]])%3
        if "-" in tc: 
            if tc=="---": al+=1
            continue
        al+=1
        if off: oof+=1
        elif CT.get(tc)=="*" and i<n-1: st.append(i+1)
    fs=sum(1 for e in ev if e[0]!="miss" and e[1]%3); whole=al>=.8*n and not[x for x in st if x<=.9*n] and oof<=20
    w0=whole; raw=rawseq(d,r); fr=frame(raw)[0] if raw else 0; whole=fr>=.9*(n-1)
    return dict(al=al/n,stops=st,oof=oof,fs=fs,w0=w0,fr=fr,atg=frame(raw,True)[0] if raw else 0,inf=sum(1 for e in ev if e[0]!="miss" and e[1]%3==0),whole=whole,missing=al<.5*n)
def rawseq(d,r):
    """target bases of the coding run(s); single-block elements with the 60 nt on both sides"""
    if any(z is None for z in r["blocks"]): return None
    o=[]
    for z in r["blocks"]:
        q,t,_=z
        if len(r["blocks"])==1: o.append(t.replace("-","")); continue
        k=0;a=e=None;L=len(q.replace("-",""))
        for i,x in enumerate(q):
            if x!="-":
                if k==F: a=i
                if k==L-F-1: e=i
                k+=1
        o.append(t[a:e+1].replace("-",""))
    return "".join(o)
def frame(s,atg=False):
    """longest stop-free run in codons, with atg: longest run from an ATG; and its sequence"""
    best=(0,"")
    for f in range(3):
        a=None if atg else f
        for i in range(f,len(s)-2,3):
            c=s[i:i+3]
            if atg and a is None and c=="ATG": a=i
            if CT.get(c)=="*":
                if a is not None and (i-a)//3>best[0]: best=((i-a)//3,s[a:i])
                a=None if atg else i+3
        if a is not None and (len(s)-a)//3>best[0]: best=((len(s)-a)//3,s[a:a+(len(s)-a)//3*3])
    return best
def ng(d,r):
    T,H,Df,_=look(d,r); S=N=sd=nd=0
    for c in d["codons"]:
        if any(x not in T for x in c): continue
        a="".join(H[x] for x in c); b="".join(T[x] for x in c)
        if a not in CT or b not in CT or "*" in(CT[a],CT[b]): continue
        for k in(a,b):
            for j in range(3):
                z=[CT[k[:j]+y+k[j+1:]] for y in "ACGT" if y!=k[j]]; s=sum(q==CT[k] for q in z)/3; S+=s/2; N+=(1-s)/2
        df=[j for j in range(3) if a[j]!=b[j]]
        if not df: continue
        ps=[]
        for o in itertools.permutations(df):
            x=a;s=m=0;ok=1
            for j in o:
                y=x[:j]+b[j]+x[j+1:]
                if CT[y]=="*": ok=0;break
                if CT[x]==CT[y]: s+=1
                else: m+=1
                x=y
            if ok: ps.append((s,m))
        if ps: sd+=sum(p[0] for p in ps)/len(ps); nd+=sum(p[1] for p in ps)/len(ps)
    jc=lambda p:-.75*math.log(1-4*p/3) if p<.74 else 9
    return jc(nd/N) if N else None,jc(sd/S) if S else None,nd,sd
cand=P[0]; tab={}
print("species | candidate: score/second, aligned, stops, codons out of frame, frameshifts, in-frame indels, whole | dN dS dN/dS")
for s in SP:
    r=E[s].get("TATDN2P1")
    if not r: print(s,"no hit"); continue
    j=judge(cand,r); dn,ds,nd,sd=ng(cand,r); print(s,r["score"],r["second"],r["chrom"],r["strand"],r["start"],"|",round(j["al"],2),j["stops"][:8],j["oof"],j["fs"],j["inf"],"stop-free",j["fr"],"from ATG",j["atg"],"WHOLE" if j["whole"] else "broken","|",round(dn or 0,3),round(ds or 0,3),round((dn or 0)/ds,2) if ds else None,"subs",round(nd),round(sd))
sets={"LIVING":[d for d in P if d["kind"]=="living"],"SINGLE":[d for d in P if d["kind"] in("single",) or d["kind"]=="living" and d["single"]],"DEAD":[d for d in P if d["kind"]=="dead"],"FEW":[d for d in P if d["kind"]=="few"]}
print("== share whole among placed (aligned >= 50 %), and median dN/dS, by species")
for s in SP:
    o=[s]
    for k,v in sets.items():
        w=n=0;dd=[]
        for d in v:
            r=E[s].get(d["name"])
            if not r or r["score"]<1.02*r["second"]: continue
            j=judge(d,r)
            if j["missing"]: continue
            n+=1;w+=j["whole"]
            if k!="DEAD" or 1:
                a,b,nd,sd=ng(d,r)
                if a is not None and b and nd+sd>=8: dd.append(a/b)
        dd.sort(); o.append("%s %d/%d %.2f dN/dS %.2f"%(k,w,n,w/max(1,n),dd[len(dd)//2] if dd else -1))
    print(" | ".join(o))
prim=[s for s in SP if s in ORD[:15]]
print("== per element: share of up to 15 simians with a whole frame"); c0=None
def sh(d):
    w=n=0
    for s in prim:
        r=E[s].get(d["name"])
        if not r: continue
        j=judge(d,r)
        if j["missing"]: continue
        n+=1; w+=j["whole"]
    return (w/n,n,w) if n>=8 else None
print("candidate",sh(cand))
for k,v in sets.items():
    x=[(sh(d),d["name"],d.get("breaks")) for d in v]; x=[y for y in x if y[0]]; h=C.Counter(min(9,int(y[0][0]*10)) for y in x); print(k,len(x),"by tenth",[h[i] for i in range(10)],"; >=80 %",sum(y[0][0]>=.8 for y in x))
    if k in("FEW",): print("  ",[(y[1],y[2],y[0]) for y in x])
json.dump({"sp":SP},open(O+"/evo/done.json","w"))
