# codeml, one dN/dS for the whole tree, for every control element through the same steps: free, fixed at 1, fixed at 0.8
import sys,gzip,json,os,re,math,subprocess as S,collections as C,multiprocessing as MP
O=sys.argv[1]; src=open("evoana.py").read().split("cand=P[0]; tab={}")[0]; a0=sys.argv; sys.argv=["x",O]; exec(src); sys.argv=a0
e2=open("evo2.py").read(); exec(e2[e2.index("TREE="):e2.index("MINSP=")])
short=lambda x:re.sub(r"([A-Z][a-z]+)_([a-z]{3})[a-z_]*",r"\1_\2",x); base=os.getcwd()
def one(job):
    d,sp,least=job; X={}; H={}
    for s in sp:
        r=E[s].get(d["name"])
        if s not in TREE or not r or r["score"]<1.05*r["second"]: continue
        T,Hh,_,_=look(d,r); q=["".join(T.get(x,"-") for x in c) for c in d["codons"]]; q=[c if c in CT and CT[c]!="*" else "---" for c in q]
        if sum(c!="---" for c in q)<.6*len(q): continue
        X[s]=q; H.update(Hh)
    if len(X)<least: return None
    q=["".join(H.get(x,"-") for x in c) for c in d["codons"]]; X["Homo_sapiens"]=[c if c in CT and CT[c]!="*" else "---" for c in q]
    k=[i for i in range(len(q)) if X["Homo_sapiens"][i]!="---" and sum(v[i]!="---" for v in X.values())>=max(3,.5*len(X))]
    if len(k)<60: return None
    t=prune(parse(TREE),set(X))
    if len(t[1])==2: a,b=t[1] if t[1][0][1] else t[1][::-1]; t=["",a[1]+[b],0]
    w=f"{base}/z{os.getpid()}"; os.makedirs(w,exist_ok=True); L={}
    open(w+"/s.phy","w").write("%d %d\n"%(len(X),3*len(k))+"".join("%s  %s\n"%(short(h),"".join(v[i] for i in k)) for h,v in X.items())); open(w+"/t.nwk","w").write("%d 1\n%s;\n"%(len(X),short(nwk(t,0))))
    for fx in(0,1,.8):
        open(w+"/codeml.ctl","w").write("seqfile = s.phy\ntreefile = t.nwk\noutfile = out\nnoisy = 0\nverbose = 0\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = 0\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 3\nfix_omega = %d\nomega = %g\ncleandata = 0\nfix_blength = 0\nmethod = 1\ngetSE = 0\n"%(fx>0,fx or .4))
        if os.path.exists(w+"/out"): open(w+"/out","w").close()
        try: S.run(["codeml","codeml.ctl"],cwd=w,capture_output=True,text=True,input="\n",timeout=900)
        except S.TimeoutExpired: return None
        o=open(w+"/out").read(); l=re.search(r"lnL\(ntime:\s*(\d+)\s+np:\s*(\d+)\):\s+(-[\d.]+)",o)
        if not l: return (d["name"],d["kind"],len(X),len(k),None)
        L[fx]=float(l.group(3))
        if not fx: om=float(re.search(r"omega \(dN/dS\) =\s+([\d.]+)",o).group(1)); tl=float(re.search(r"tree length =\s+([\d.]+)",o).group(1))
    p=lambda x:math.erfc(math.sqrt(max(0,x)/2)); d1=2*(L[0]-L[1]); d8=2*(L[0]-L[.8])
    return (d["name"],d["kind"],len(X),len(k),round(om,3),round(tl,2),round(d1,2),p(d1),om<1 and p(d1)<1e-3 and om<.8 and d8>3.84)
cand=P[0]; nm=lambda d:d["kind"]; res={}
if __name__=="__main__":
    with MP.get_context("fork").Pool(int(os.environ.get("CPUS","4"))) as pool:
        for label,sp,least in(("simians",[s for s in SP if s in ORD[:15]],8),("all",SP,18)):
            jobs=[(d,sp,least) for d in P if d["kind"] in("cand","living","single","dead","copy","few")]
            r=[x for x in pool.imap_unordered(one,jobs) if x]; res[label]=r; bad=[x for x in r if x[4] is None]; r=[x for x in r if x[4] is not None]
            c=next(x for x in r if x[0]=="TATDN2P1"); print("==",label,"elements",len(r),"failed",len(bad),"candidate",c,flush=True)
            si={d["name"] for d in P if d["kind"]=="single" or d["kind"]=="living" and d.get("single")}
            for k,f in(("LIVING",lambda x:x[1]=="living"),("SINGLE",lambda x:x[0] in si),("DEAD",lambda x:x[1]=="dead"),("DEAD >= 300 codons",lambda x:x[1]=="dead" and x[3]>=300),("DEAD 0.5-2x tree length",lambda x:x[1]=="dead" and .5<=x[5]/c[5]<=2),("FEW",lambda x:x[1]=="few")):
                v=sorted(x[4] for x in r if f(x)); n=len(v)
                if n: print("  ",k,n,"omega 5,25,50,75,95 %",[v[int((n-1)*q)] for q in(.05,.25,.5,.75,.95)],"| at or under the candidate",sum(y<=c[4] for y in v),"| pass (<1 with p<0.001, upper limit <0.8)",sum(x[8] for x in r if f(x)))
            print("   dead at or under the candidate:",sorted((x[4],x[0],x[2],x[3],x[5],x[6]) for x in r if x[1]=="dead" and x[4]<=c[4])[:40],flush=True)
    json.dump(res,open(O+"/evo/omega.json","w"))
