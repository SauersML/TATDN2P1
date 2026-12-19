import sys,os,json,re,subprocess as S,collections as C,math
O=sys.argv[1]; step=sys.argv[2]
src=open("evoana.py").read().split("cand=P[0]; tab={}")[0]; a0=sys.argv; sys.argv=["x",O]; exec(src); sys.argv=a0
e2=open("evo2.py").read(); exec(e2[e2.index("TREE="):e2.index("MINSP=")])
D=O+"/cml/"; os.makedirs(D,exist_ok=True); cand=P[0]
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
if step=="build":
    X={};st={}
    for s in SP:
        r=E[s].get("TATDN2P1")
        if not r or r["score"]<1.05*r["second"]: st[s]=(0,"no copy or no unique place"); continue
        q=rawseq(cand,r); k,o=frame(q,True); st[s]=(k,"")
        if k>=.8*652: X[s]=o
    X["Homo_sapiens"]=open("orf.fa").read().split("\n")[1][:-3]; print("longest frame from an ATG",{s:v[0] for s,v in st.items()})
    par={}
    for x in open("parents.fa").read().split(">")[1:]:
        h,q=x.split("\n",1); par[h.strip()]=q.replace("\n","")[:-3]
    allq={s+"_X":q for s,q in X.items()}; allq.update(par)
    open("p.fa","w").write("".join(">%s\n%s\n"%(h,tr(q).replace("*","X")) for h,q in allq.items()))
    al=S.run("mafft --quiet --maxiterate 1000 --localpair p.fa",shell=True,capture_output=True,text=True,check=True).stdout; A={}
    for x in al.split(">")[1:]:
        h,q=x.split("\n",1); A[h.strip()]=q.replace("\n","").upper()
    h0=A["Homo_sapiens_X"]; C_={}
    for h,a in A.items():
        o=[];k=0
        for b,z in zip(a,h0):
            cd=allq[h][3*k:3*k+3] if b!="-" else "---"; k+=b!="-"
            if z!="-": o.append(cd if cd in CT and CT[cd]!="*" else "---")
        C_[h]=o
    PA={h:C_[h] for h in par}; X={s:C_[s+"_X"] for s in X}; st={s:dict(whole=True) for s in X}
    json.dump(dict(X=X,par=PA,whole={s:bool(v["whole"]) for s,v in st.items()}),open(D+"aln.json","w"))
    print("X copies",len(X),"whole",[s for s in X if st[s]["whole"]]); print("broken",[s for s in X if not st[s]["whole"]]); print("parents",len(PA))
    open(D+"all.fa","w").write("".join(">%s_X\n%s\n"%(s,"".join(q)) for s,q in X.items())+"".join(">%s\n%s\n"%(h,"".join(q)) for h,q in PA.items()))
    S.run(["iqtree2","-s",D+"all.fa","-m","GTR+G4","-B","1000","-T","2","--prefix",D+"gt","-quiet","-redo"],check=True); print("gene tree",open(D+"gt.treefile").read())
else:                                                   # one codeml run: name set(X/XW/PX/PXW/comb/combW) label fix
    d=json.load(open(D+"aln.json")); nm,st_,lab,fix=sys.argv[3:7]; fix=float(fix); w=st_.endswith("W"); s0=st_.rstrip("W")
    prim=set(ORD[:18])|{"Homo_sapiens"}; sim=set(ORD[:15])|{"Homo_sapiens"}; ape=set(ORD[:7])|{"Homo_sapiens"}; hom=set(ORD[:5])|{"Homo_sapiens"}
    use=[s for s in d["X"] if (not w or d["whole"][s]) and (s0 in("X","comb") or s in(sim if s0=="S" else prim))]
    t=prune(parse(TREE),set(use))
    if s0!="comb" and len(t[1])==2:
        a,b=t[1] if t[1][0][1] else t[1][::-1]; t=["",a[1]+[b],0]
    def leaves(t): return {t[0]} if not t[1] else set().union(*map(leaves,t[1]))
    grp={"hum":{"Homo_sapiens"},"hom":hom,"ape":ape,"sim":sim}.get(lab)
    def show(t,suf,mark=None,L=None):
        q=leaves(t); s="("+",".join(show(c,suf,mark,L) for c in t[1])+")" if t[1] else t[0]+suf
        if L and mark and q<=mark and not(t is top and lab!="stem"): s+=" "+L
        return s
    top=t; seqs={s+"_X":d["X"][s] for s in use}
    if s0=="comb":
        pt=prune(parse(TREE),{h[:-4] for h in d["par"]}); top=t; m="Monodelphis_domestica_PAR"
        x=show(t,"_X",set(use),"#2") if lab in("crown","stem") else None
        x="("+",".join(show(c,"_X",set(use),"#%d"%(2 if lab=="crown" else 1)) for c in t[1])+")"+(" #1" if lab=="crown" else " #2")
        top=pt; tree="(%s,%s,%s);"%(x,show(pt,"_PAR"),m); seqs.update(d["par"]); seqs={h:q for h,q in seqs.items() if h in re.findall(r"[A-Za-z_]+(?:_X|_PAR)",tree)}
    else:
        tree=show(t,"_X",grp,"#1")+";"
    cols=[i for i in range(652) if sum(q[i]!="---" for q in seqs.values())>=max(3,.3*len(seqs))]
    sn=lambda x:re.sub(r"([A-Z][a-z]+)_([a-z]{3})[a-z_]*(_X|_PAR)",r"\1_\2\3",x); k0=len(seqs); seqs={sn(h):q for h,q in seqs.items()}; tree=sn(tree); assert len(seqs)==k0 and all(tree.count(h)==1 for h in seqs),"names"
    open("s.phy","w").write("%d %d\n"%(len(seqs),3*len(cols))+"".join("%s  %s\n"%(h,"".join(q[i] for i in cols)) for h,q in seqs.items())); open("t.nwk","w").write("%d 1\n%s\n"%(len(seqs),tree))
    lb="#" in tree
    open("codeml.ctl","w").write("seqfile = s.phy\ntreefile = t.nwk\noutfile = out\nnoisy = 0\nverbose = 0\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = %d\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 3\nfix_omega = %d\nomega = %s\ncleandata = 0\nfix_blength = 0\nmethod = %d\ngetSE = 0\n"%(2 if lb else 0,fix>0,"%g"%fix if fix else "0.4",1))
    r=S.run(["codeml","codeml.ctl"],capture_output=True,text=True,input="\n")
    if not os.path.exists("out"): print("codeml said",r.returncode,r.stdout[-1500:],r.stderr[-500:],tree[:600]); sys.exit(3)
    o=open("out").read(); l=re.search(r"lnL\(ntime:\s*(\d+)\s+np:\s*(\d+)\):\s+(-[\d.]+)",o); w_=re.search(r"w \(dN/dS\) for branches:\s+(.*)",o) or re.search(r"omega \(dN/dS\) =\s+(.*)",o)
    print("RUN",nm,"set",st_,"label",lab,"fix",fix,"taxa",len(seqs),"codons",len(cols),"np",l and l.group(2),"lnL",l and l.group(3),"omega",w_ and w_.group(1)); 
    if not l: print(r.stdout[-800:],o[-300:]); sys.exit(3)
    m=re.search(r"\n(\(.*_X.*:.*\);)",o); print("TREE",nm,m and m.group(1)[:6000])
