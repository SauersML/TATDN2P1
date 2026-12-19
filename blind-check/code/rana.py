import sys,gzip,json,math,os,collections as C
O=sys.argv[1]; R=O+"/rb/"; DS=[d for d in("D1","D2","D3") if os.path.exists(R+d+".json.gz")]
J={d:json.load(gzip.open(R+d+".json.gz","rt")) for d in DS}; P={d["name"]:d for d in json.load(open(O+"/ref/panel.json"))}
T={}
for l in open(R+"targets.tsv"):
    a=l.rstrip("\n").split("\t"); T[a[0]]=(a[1],a[2],a[3],[tuple(map(int,y.split("-"))) for y in a[4].split(",")],int(a[5]),int(a[6]),int(a[7]))
tpm={}
for l in gzip.open(O+"/rna/gtex10.gct.gz","rt"):
    a=l.rstrip("\n").split("\t")
    if len(a)<10: continue
    if a[0]=="Name": ti=a.index("Testis"); continue
    tpm[a[0].split(".")[0]]=float(a[ti])
print("donors",DS,"P-sites in single-gene transcripts",{d:J[d]["total"] for d in DS},"offsets",{d:J[d]["off"] for d in DS})
def binom_p(k,n,p=1/3):
    if n==0: return 1
    lg=lambda i:math.lgamma(n+1)-math.lgamma(i+1)-math.lgamma(n-i+1)+i*math.log(p)+(n-i)*math.log(1-p)
    return min(1,sum(math.exp(lg(i)) for i in range(k,n+1)))
def wilson(k,n):
    if n==0: return(0,1)
    z=1.96;p=k/n;c=(p+z*z/2/n)/(1+z*z/n);h=z*math.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return(round(c-h,2),round(c+h,2))
def g2t(t):
    k,c,s,x,L,u,v=T[t]; m={};o=0
    for a,b in (x if s=="+" else x[::-1]):
        for i in range(b-a): m[a+i if s=="+" else b-1-i]=o+i
        o+=b-a
    return m
def stat(t,cl=("strict",)):
    kind,c,s,x,L,u,v=T[t]; d=P.get(t); fm={}
    if kind in("dead","few"):
        m=g2t(t)
        for i,cod in enumerate(d["codons"]):
            for j,g in enumerate(cod):
                if g in m: fm[m[g]]=(i,j)
        nc=len(d["codons"])
    else:
        for q in range(u,v): fm[q]=((q-u)//3,(q-u)%3)
        nc=(v-u)//3
    f=[0,0,0];pos=[set(),set(),set()];don=C.Counter();cods=C.Counter();u3=u5=anti=0;dist=[]
    for D in DS:
        for p,k,n,mm,b,k2,st,off,q,w in J[D]["E"].get(t,[]):
            if k2 not in cl: continue
            if st=="-": anti+=n; continue
            y=p+off
            if y in fm:
                i,j=fm[y]
                if i<nc-1 or kind in("dead","few"): f[j]+=n; pos[j].add((D,y)); don[D]+=n; cods[i]+=n if j==0 else 0
            elif y>=v and y<v+300: u3+=n
            elif y<u: u5+=n
    n=sum(f); np_=sum(map(len,pos)); l3=min(300,L-v); half=[sum(z for i,z in cods.items() if (i<nc/2)==h) for h in(True,False)]
    dens=n/(3*nc) if nc else 0; d3=u3/l3 if l3>30 else None
    return dict(t=t,kind=kind,n=n,f=f,npos=np_,p0=len(pos[0]),don=dict(don),cod=sum(1 for z in cods.values() if z),nc=nc,half=half,u3=u3,l3=l3,u5=u5,anti=anti,f0dens=1000*f[0]/(3*nc) if nc else 0,dens=1000*dens,d3=None if d3 is None else 1000*d3,cods=cods)
def yes(s):
    if s["n"]<30 or sum(z>0 for z in s["don"].values())<2 or min(s["half"])<=0: return False
    if s["p0"]/max(1,s["npos"])<=1/3 or binom_p(s["p0"],s["npos"])>=1e-3: return False
    return s["d3"] is None or s["dens"]>=3*s["d3"]
S={t:stat(t) for t in T if T[t][0]!="cal" and T[t][6]>T[t][5]}
c=S["TATDN2P1"]; print("CANDIDATE strict",{k:v for k,v in c.items() if k!="cods"}); print("  frame-0 share reads",round(c["f"][0]/max(1,c["n"]),3),wilson(c["f"][0],c["n"]),"positions",c["p0"],"/",c["npos"],"p =",binom_p(c["p0"],c["npos"]),"YES (without ranks)",yes(c))
c2=stat("TATDN2P1",("strict","loose","shared")); print("  all reads that fit here with <= 1 mismatch",c2["f"],c2["don"],"3'",c2["u3"])
print("  codons with reads (decile of ORF)",[sum(z for i,z in c["cods"].items() if i*10//c["nc"]==k) for k in range(10)],"first codons",{i+1:c["cods"][i] for i in range(12) if c["cods"][i]})
w=C.Counter()
for D in DS:
    for e in J[D]["E"].get("TATDN2P1",[]): w[(e[5],e[9].split(":")[0] if e[9] else "")]+=e[2]
print("  where the not strict reads fit too",w.most_common(12))
for k in("living","known","dead","few"):
    q=[s for s in S.values() if s["kind"]==k]
    if k=="dead": q=[s for s in q if P[s["t"]]["chrom"]=="chrX" or P[s["t"]].get("set200")]+[]
    b=[s for s in q if s["n"]>=30]; y=[s for s in q if yes(s)]; r=sorted(s["f"][0]/s["n"] for s in b); print(k,"targets",len(q),">=30 strict P-sites",len(b),"YES",len(y),"frame-0 share 5,50,95 %",[round(r[int(len(r)*x)],2) for x in(.05,.5,.95)] if r else None,"in-frame density median, 95 %, max",[round(sorted(s["f0dens"] for s in q)[int((len(q)-1)*x)],2) for x in(.5,.95,1)],"candidate",round(c["f0dens"],2),"share under candidate",round(sum(s["f0dens"]<c["f0dens"] for s in q)/max(1,len(q)),3))
    if k!="living": print("   YES:",[(s["t"],s["n"],round(s["f"][0]/s["n"],2),s["nc"]) for s in sorted(y,key=lambda s:-s["n"])][:25])
al=[s for s in S.values() if s["kind"]=="dead"]; print("all dead incl. autosomes",len(al),"YES",sum(map(yes,al)),"share under candidate's in-frame density",round(sum(s["f0dens"]<c["f0dens"] for s in al)/len(al),3))
near=[s for s in S.values() if s["kind"]=="living" and c["n"]/3<=s["n"]<=c["n"]*3]; r=sorted(s["f"][0]/s["n"] for s in near); print("living with similar counts",len(near),"share with a lower frame-0 share",round(sum(x<c["f"][0]/max(1,c["n"]) for x in r)/max(1,len(r)),3))
te=[]
for s in S.values():
    if s["kind"]=="living":
        g=P[s["t"]]["gene"]; x=tpm.get(g,0)
        if x>=.5: te.append((s["n"]/(x*s["nc"]*3/1000),s["t"]))
te.sort(); x=tpm.get("ENSG00000198414"); print("GTEx testis TPM",x,"translation efficiency of living 10,50,90 %",[round(te[int(len(te)*q)][0],1) for q in(.1,.5,.9)],"candidate",round(c["n"]/(x*1.959),1),"rank",round(sum(t[0]<c["n"]/(x*1.959) for t in te)/len(te),3),"expected P-sites at 10th percentile",round(te[len(te)//10][0]*x*1.959))
for t in("TATDN2P3","TATDN2P2","TATDN2"):
    k=C.Counter()
    for D in DS:
        for e in J[D]["E"].get(t,[]): k[(e[5],e[6])]+=e[2]
    print(t,dict((" ".join(a),b) for a,b in k.items()),S.get(t) and S[t]["f"])
json.dump([{k:v for k,v in s.items() if k!="cods"} for s in S.values()],open(R+"stat.json","w"))
