import sys,gzip,json,subprocess as S,collections as C,os,re
O,sp=sys.argv[1:3]; n=os.environ.get("CPUS","2"); T="chrX"
from Bio import Align
G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"
fai={}
for l in open(G+".fai"):
    a=l.split("\t"); fai[a[0]]=tuple(map(int,a[1:5]))
f=open(G,"rb")
def fetch(c,s,e):
    N,off,lb,lw=fai[c]; f.seek(off+s//lb*lw+s%lb); return f.read(off+(e//lb)*lw+e%lb-(off+s//lb*lw+s%lb)).replace(b"\n",b"").decode()
tab=str.maketrans("ACGTNacgtn","TGCANtgcan"); rc=lambda s:s[::-1].translate(tab)
P=[d for d in json.load(open(O+"/ref/panel.json")) if d["chrom"]=="chrX"]
have={d["name"] for d in P}
for d in json.load(open(O+"/ref/single.json")):
    if d["name"] not in have: d["kind"]="single"; P.append(d)
F=60; Q=[]                                             # blocks: contiguous coding runs, flank F
for k,d in enumerate(P):
    g=[x for c in d["codons"] for x in c]; g=sorted(g); a=g[0]; bl=[]
    for x,y in zip(g,g[1:]+[10**12]):
        if y-x>60: bl.append((a,x+1)); a=y
    d["blocks"]=bl if d["strand"]=="+" else bl[::-1]
    for j,(a,b) in enumerate(d["blocks"]):
        q=fetch("chrX",a-F,b+F); Q.append((k,j,q if d["strand"]=="+" else rc(q)))
low=sum(c.islower() for _,_,q in Q for c in q)/sum(len(q) for _,_,q in Q); print("blocks",len(Q),"bp",sum(len(q) for _,_,q in Q),"lower case share",round(low,3))
open("q.fa","w").write("".join(">%d_%d\n%s\n"%(k,j,q) for k,j,q in Q)); QS={(k,j):q.upper() for k,j,q in Q}
seqs={};nm=None;buf=[]
for l in gzip.open(f"{O}/x/{sp}.fna.gz","rt"):
    if l[0]==">":
        if nm: seqs[nm]="".join(buf)
        nm=l[1:].split()[0]; buf=[]
    else: buf.append(l.strip())
seqs[nm]="".join(buf); 
for s in seqs: seqs[s]=seqs[s].upper()
open("t.fa","w").write("".join(">%s\n%s\n"%x for x in seqs.items())); print(sp,{s:len(x) for s,x in seqs.items()})
S.run(["makeblastdb","-in","t.fa","-dbtype","nucl","-out","t"],check=True,stdout=S.DEVNULL)
for k in range(4):
    try: S.run(["blastn","-task","blastn","-word_size","11","-query","q.fa","-db","t","-evalue","1e-4","-max_target_seqs","5","-max_hsps","60","-num_threads",n,"-outfmt","6 qseqid sseqid pident length qstart qend sstart send bitscore","-out","h.tsv"],check=True); break
    except S.CalledProcessError as x: print("blastn died",k,x.returncode,S.run("df -h . | tail -1; ls -la h.tsv",shell=True,capture_output=True,text=True).stdout); import time; time.sleep(30)
else: sys.exit(5)
H=C.defaultdict(lambda:C.defaultdict(list))
for l in open("h.tsv"):
    a=l.split("\t"); k,j=map(int,a[0].split("_")); qs,qe,s,e=map(int,a[4:8]); st="+" if s<e else "-"
    H[k][(a[1],st)].append((min(s,e)-1,max(s,e),j,qs-1,qe,float(a[8])))
al=Align.PairwiseAligner(); al.mode="global"; al.match_score=5; al.mismatch_score=-4; al.open_gap_score=-16; al.extend_gap_score=-3
al.target_end_gap_score=0.0                             # gaps in the query at the window's ends are free (query = second sequence)
try: al.query_end_gap_score=0.0
except Exception: pass
out={}
for k,d in enumerate(P):
    span=max(b for a,b in d["blocks"])-min(a for a,b in d["blocks"]); W=int(span*1.6)+3000; best=[]
    for (c,st),h in H[k].items():
        h.sort(); 
        for i in range(len(h)):
            m={}
            for x in h[i:]:
                if x[1]>h[i][0]+W: break
                m.setdefault(x[2],[]).append(x)
            sc=0
            for j,v in m.items():                       # chained score per block, HSPs that don't overlap on the query
                v=sorted(v,key=lambda x:-x[5]); u=[]
                for x in v:
                    if all(x[3]>=y[4]-15 or x[4]<=y[3]+15 for y in u): u.append(x); sc+=x[5]
            best.append((sc,c,st,h[i][0],min(h[i][0]+W,len(seqs[c]))))
    best.sort(reverse=True)
    if not best: continue
    sc,c,st,a0,b0=best[0]; sec=next((b[0] for b in best if b[1]!=c or b[4]<a0 or b[3]>b0),0)
    r=dict(score=round(sc),second=round(sec),chrom=c,strand=st,start=a0,blocks=[])
    for j,(a,b) in enumerate(d["blocks"]):
        q=QS[(k,j)]; h=[x for x in H[k][(c,st)] if x[2]==j and a0<=x[0] and x[1]<=b0]
        if not h: r["blocks"].append(None); continue
        h.sort(key=lambda x:-x[5]); u=[h[0]]
        for x in h[1:]:                                # collinear with the best piece
            dg=lambda y:(y[0]-y[3]) if st=="+" else (y[1]+y[3])
            if abs(dg(x)-dg(u[0]))<1500 and x[5]>40: u.append(x)
        if st=="+": lo=min(x[0]-x[3] for x in u); hi=max(x[1]+len(q)-x[4] for x in u)
        else: lo=min(x[0]-(len(q)-x[4]) for x in u); hi=max(x[1]+x[3] for x in u)
        lo=max(0,lo-60); hi=min(len(seqs[c]),hi+60)
        if hi-lo>len(q)+6000 or hi-lo<30: hi=min(hi,lo+len(q)+6000)
        t=seqs[c][lo:hi]; t=t if st=="+" else rc(t)
        A=al.align(t,q)[0]; ti=0; qi=0; ta=[];qa=[]
        for (t0,t1),(q0,q1) in zip(*A.aligned):
            if t0>ti: ta.append(t[ti:t0]); qa.append("-"*(t0-ti))
            if q0>qi: ta.append("-"*(q0-qi)); qa.append(q[qi:q0])
            ta.append(t[t0:t1]); qa.append(q[q0:q1]); ti,qi=t1,q1
        if qi<len(q): ta.append("-"*(len(q)-qi)); qa.append(q[qi:])
        if ti<len(t): ta.append(t[ti:]); qa.append("-"*(len(t)-ti))
        ta="".join(ta); qa="".join(qa); i=qa.index(q[0]) if qa[0]=="-" else 0; e=len(qa.rstrip("-"))
        r["blocks"].append([qa[i:e],ta[i:e],lo if st=="+" else hi])
    out[d["name"]]=r
os.makedirs(O+"/evo",exist_ok=True); json.dump(out,gzip.open(f"{O}/evo/{sp}.json.gz.part","wt")); os.rename(f"{O}/evo/{sp}.json.gz.part",f"{O}/evo/{sp}.json.gz")
kd=C.Counter(d["kind"] for d in P); kf=C.Counter(d["kind"] for d in P if d["name"] in out); print(sp,"placed",{x:"%d/%d"%(kf[x],kd[x]) for x in kd})
r=out.get("TATDN2P1"); print("candidate",r and (r["score"],r["second"],r["chrom"],r["strand"],r["start"]))
if r:
    q,t,_=r["blocks"][0]; s=t.replace("-",""); print(sum(x==y for x,y in zip(q,t)),len(q),"gaps",[(m.start(),len(m.group())) for m in re.finditer("-+",t)],"ins",[(m.start(),len(m.group())) for m in re.finditer("-+",q)]); print(t)
