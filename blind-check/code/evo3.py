# dead copies simulated along the neutral tree of chrX; human kept open; how many species still have a whole frame?
import sys,json,os,re,random,math,gzip,collections as C
O=sys.argv[1]; NR=int(sys.argv[2]); a0=sys.argv
src=open("evoana.py").read().split("cand=P[0]; tab={}")[0]; sys.argv=["x",O]; exec(src); sys.argv=a0; cand=P[0]
e2=open("evo2.py").read(); exec(e2[e2.index("TREE="):e2.index("MINSP=")])
tree=parse(open(O+"/evo/neutral.nwk").read().strip()); ind=json.load(open(O+"/evo/indel.json")); iq=open(O+"/evo/neutral.iqtree").read()
rt={m.group(1):float(m.group(2)) for m in re.finditer(r"(A-C|A-G|A-T|C-G|C-T|G-T): ([\d.]+)",iq)}; pi={m.group(1):float(m.group(2)) for m in re.finditer(r"pi\((\w)\) = ([\d.]+)",iq)}
Q={a:{b:rt["-".join(sorted(a+b))]*pi[b] for b in "ACGT" if b!=a} for a in "ACGT"}; mu=sum(pi[a]*sum(Q[a].values()) for a in "ACGT"); Q={a:{b:x/mu for b,x in q.items()} for a,q in Q.items()}; out={a:sum(q.values()) for a,q in Q.items()}; mx=max(out.values())
def dist(t,path=0,D=None):
    D={} if D is None else D
    if not t[1]: D[t[0]]=path+t[2]
    for c in t[1]: dist(c,path+t[2],D)
    return D
def pathlen(a,b):                                      # tree distance
    def anc(t,x,p=()):
        if t[0]==x and not t[1]: return p+(id(t),),{id(t):t[2]}
        for c in t[1]:
            r=anc(c,x,p+(id(t),))
            if r: r[1][id(t)]=t[2]; return r
    pa,la=anc(tree,a);pb,lb=anc(tree,b); s=set(pa)^set(pb); la.update(lb); return sum(la[i] for i in s)
fs=inf=den=0
for s,(n,f,i) in ind.items():
    if s in ORD[:15]: d=pathlen("Homo_sapiens",s); fs+=f; inf+=i; den+=n*d
print("simians: frameshift indels per bp and unit length",round(fs/den,4),"in-frame",round(inf/den,4))
rf,ri=fs/den,inf/den
def leaves(t): return {t[0]} if not t[1] else set().union(*map(leaves,t[1]))
hum=[]; r=next(E[s]["TATDN2P1"] for s in SP if E[s].get("TATDN2P1")); T0,H,_,_=look(cand,r); seq0="".join(H[x] for c in cand["codons"] for x in c); L=len(seq0); n=L//3; lim=int(.9*n)
START={"human sequence":seq0}
if os.path.exists(O+"/cml/anc.json"): START.update(json.load(open(O+"/cml/anc.json")))
obs={}
for s in SP:
    r=E[s].get("TATDN2P1")
    if r and r["score"]>=1.05*r["second"]:
        j=judge(cand,r)
        if not j["missing"]: obs[s]=j["whole"]
print("observed whole",sum(obs.values()),"of",len(obs)); rnd=random.Random(5)
def pois(m):
    if m>30: return max(0,round(rnd.gauss(m,m**.5)))
    k=0;p=math.exp(-m);s=p;u=rnd.random()
    while u>s: k+=1;p*=m/k;s+=p
    return k
def evolve(seq,sh,b,keep):
    """seq list, sh list of (codon, shift). returns whether whole, new state"""
    nm=pois(b*L*mx); nf=pois(b*L*rf)
    ev=["s"]*nm+["f"]*nf; rnd.shuffle(ev); seq=seq[:]; sh=sh[:]
    for e in ev:
        if e=="s":
            i=rnd.randrange(L); a=seq[i]
            if rnd.random()>out[a]/mx: continue
            u=rnd.random()*out[a]
            for c,x in Q[a].items():
                u-=x
                if u<=0: break
            k=i//3*3; cod=seq[k:k+3]; cod[i-k]=c
            if CT["".join(cod)]=="*" and k//3<n-1 and k//3+1<=lim:
                if keep: continue
                return False,None,None
            seq[i]=c
        else:
            z=sorted(sh+[(rnd.randrange(n),rnd.choice((1,2)))]); oof=0;st=0
            for q,(p,d) in enumerate(z):
                st=(st+d)%3; nx=z[q+1][0] if q+1<len(z) else n
                if st: oof+=nx-p
            if oof>20:
                if keep: continue
                return False,None,None
            sh=z
    return True,seq,sh
def run(t,seq,sh,res):
    keep="Homo_sapiens" in lv[id(t)]; ok,s,h=evolve(seq,sh,t[2],keep)
    if not ok: return
    if not t[1]: res.add(t[0]); return
    for c in t[1]: run(c,s,h,res)
lv={}
def mark(t):
    lv[id(t)]=leaves(t)
    for c in t[1]: mark(c)
def test(name,t,start,cond=True):
    mark(t); use=[s for s in lv[id(t)] if s in obs]; o=sum(obs[s] for s in use); cnt=C.Counter()
    b0=t[2]; t[2]=0
    if not cond:
        for x in lv: lv[x]=lv[x]-{"Homo_sapiens"}
    h=0;w=C.Counter()
    for _ in range(NR):
        res=set(); run(t,list(start),[],res); k=sum(s in res for s in use); cnt[k]+=1; h+="Homo_sapiens" in res
        for s in res: w[s]+=1
    t[2]=b0; ks=sorted(cnt.elements()); print(name,"| species",len(use),"observed whole",o,"| simulated median",ks[len(ks)//2],"95 %",ks[int(len(ks)*.95)],"max",ks[-1],"| p(>= observed) =",(sum(v for k,v in cnt.items() if k>=o)+1)/(NR+1),"| human whole",h/NR); print("   simulated share whole:",{s:round(w[s]/NR,3) for s in ORD if s in use})
def find(t,S_):
    if not S_<=leaves(t): return None
    for c in t[1]:
        r=find(c,S_)
        if r: return r
    return t
def reroot(t,A):
    """root in the middle of the branch that parts the leaves A from the others"""
    adj=C.defaultdict(list); name={}
    def add(n):
        name[id(n)]=n[0]
        for c in n[1]: adj[id(n)].append((id(c),c[2])); adj[id(c)].append((id(n),c[2])); add(c)
    add(t); hold.append(t)
    def side(x,frm): return {name[x]} if len(adj[x])==1 else set().union(*(side(y,x) for y,_ in adj[x] if y!=frm))
    def build(x,frm,b): return [name[x] if len(adj[x])==1 else "",[build(y,x,z) for y,z in adj[x] if y!=frm],b]
    for x in list(adj):
        for y,b in adj[x]:
            if side(y,x)==A: return ["",[build(y,x,b/2),build(x,y,b/2)],0]
    raise SystemExit("no branch parts "+str(A))
hold=[]; hs={"Homo_sapiens"}; here=set(obs)|hs; prim_=set(ORD[:19])|hs|set(ORD[19:24])
sub=lambda K: prune(parse(open(O+"/evo/neutral.nwk").read().strip()),K)
tree=reroot(sub(here),here-prim_); sim=reroot(sub(here&(set(ORD[:15])|hs)),here&set(ORD[12:15])); cat=reroot(sub(here&(set(ORD[:12])|hs)),here&set(ORD[7:12]))
print("root of all: ",[len(leaves(c)) for c in tree[1]],"simians",[sorted(leaves(c)) for c in sim[1]],"catarrhines",[len(leaves(c)) for c in cat[1]])
for nm,st in START.items():
    test("all with the copy, start "+nm,tree,st); test("simians, start "+nm,sim,st); test("catarrhines, start "+nm,cat,st)
test("simians, human not kept open",sim,seq0,False); test("all, human not kept open",tree,seq0,False)
