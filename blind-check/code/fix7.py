import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/")
def sub(f,*r):
    s=open(d+f).read()
    for a,b in r: assert s.count(a)==1,(f,a,s.count(a)); s=s.replace(a,b)
    open(d+f,"w").write(s)
sub("evoana.py",
("def ng(d,r):",'''def rawseq(d,r):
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
def ng(d,r):'''),
("    return dict(al=al/n,stops=st,oof=oof,fs=fs,","    w0=whole; raw=rawseq(d,r); fr=frame(raw)[0] if raw else 0; whole=fr>=.9*(n-1)\n    return dict(al=al/n,stops=st,oof=oof,fs=fs,w0=w0,fr=fr,atg=frame(raw,True)[0] if raw else 0,"),
('"WHOLE" if j["whole"] else "broken","|"','"stop-free",j["fr"],"from ATG",j["atg"],"WHOLE" if j["whole"] else "broken","|"'),
)
s=open(d+"cml.py").read(); i=s.index("    hum=[];X={};st={}\n"); j=s.index("    json.dump(dict(X=X")
s=s[:i]+'''    X={};st={}
    for s in SP:
        r=E[s].get("TATDN2P1")
        if not r or r["score"]<1.05*r["second"]: st[s]=(0,"no copy or no unique place"); continue
        q=rawseq(cand,r); k,o=frame(q,True); st[s]=(k,"")
        if k>=.8*652: X[s]=o
    X["Homo_sapiens"]=open("orf.fa").read().split("\\n")[1][:-3]; print("longest frame from an ATG",{s:v[0] for s,v in st.items()})
    par={}
    for x in open("parents.fa").read().split(">")[1:]:
        h,q=x.split("\\n",1); par[h.strip()]=q.replace("\\n","")[:-3]
    allq={s+"_X":q for s,q in X.items()}; allq.update(par)
    open("p.fa","w").write("".join(">%s\\n%s\\n"%(h,tr(q).replace("*","X")) for h,q in allq.items()))
    al=S.run("mafft --quiet --maxiterate 1000 --localpair p.fa",shell=True,capture_output=True,text=True,check=True).stdout; A={}
    for x in al.split(">")[1:]:
        h,q=x.split("\\n",1); A[h.strip()]=q.replace("\\n","").upper()
    h0=A["Homo_sapiens_X"]; C_={}
    for h,a in A.items():
        o=[];k=0
        for b,z in zip(a,h0):
            cd=allq[h][3*k:3*k+3] if b!="-" else "---"; k+=b!="-"
            if z!="-": o.append(cd if cd in CT and CT[cd]!="*" else "---")
        C_[h]=o
    PA={h:C_[h] for h in par}; X={s:C_[s+"_X"] for s in X}; st={s:dict(whole=True) for s in X}
'''+s[j:]
open(d+"cml.py","w").write(s)
