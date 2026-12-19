import sys,re,gzip,json,collections as C
O=sys.argv[1]; G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"; T="${MSI_SCRATCH}/genenew-selection/ref/gencode.v50.primary_assembly.annotation.gtf.gz"
fai={}
for l in open(G+".fai"):
    a=l.split("\t"); fai[a[0]]=tuple(map(int,a[1:5]))
f=open(G,"rb")
def fetch(c,s,e):
    n,off,lb,lw=fai[c]; s=max(0,s); e=min(e,n); f.seek(off+s//lb*lw+s%lb); return f.read(off+(e//lb)*lw+e%lb-(off+s//lb*lw+s%lb)).replace(b"\n",b"").decode().upper()
rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
at=lambda k,s:(re.search(k+' "([^"]+)"',s) or [0,""])[1]
ex=C.defaultdict(list);cd=C.defaultdict(list);inf={};ms={}
for l in gzip.open(T,"rt"):
    a=l.rstrip("\n").split("\t")
    if len(a)<9 or a[0] not in fai or a[2] not in("exon","CDS","stop_codon"): continue
    t=at("transcript_id",a[8])
    if a[2]=="exon": ex[t].append((int(a[3])-1,int(a[4]))); inf[t]=(a[0],a[6],at("gene_name",a[8]),at("gene_type",a[8]))
    elif "MANE_Select" in a[8]: cd[t].append((int(a[3])-1,int(a[4]))); ms[t]=1
P=json.load(open(O+"/ref/panel.json")); byg={}
for t in ms: byg[inf[t][2]]=t
names={d["name"] for d in P}; W=open(O+"/rb/targets.fa","w"); I=open(O+"/rb/targets.tsv","w"); own=open("own.fa","w"); n=C.Counter()
def spl(t):
    c,s=inf[t][:2]; x=sorted(ex[t]); q="".join(fetch(c,*y) for y in x); return (rc(q) if s=="-" else q),x
def put(name,kind,c,s,x,q,u,v):                      # u,v: coding part in target coordinates (0-based, v after the stop)
    W.write(">%s\n%s\n"%(name,q)); I.write("\t".join(map(str,[name,kind,c,s,",".join("%d-%d"%y for y in x),len(q),u,v]))+"\n"); n[kind]+=1
def cdspos(t):
    s=inf[t][1]; x=sorted(ex[t]); a=min(y[0] for y in cd[t]); b=max(y[1] for y in cd[t])-1; L=sum(z-y for y,z in x)
    def tp(g):
        o=0
        for y,z in x:
            if g>=z: o+=z-y
            else: return o+g-y
    u,v=tp(a),tp(b); return (u,v+1) if s=="+" else (L-1-v,L-u)
done=set()
for d in P:
    if d["name"] in done: continue
    done.add(d["name"])
    if d["kind"] in("living","known"):
        t=byg.get(d["name"]) 
        if not t: print("no transcript",d["name"]); continue
        q,x=spl(t); put(d["name"],d["kind"],inf[t][0],inf[t][1],x,q,*cdspos(t)); k0,k1=min(ex[t])[0],max(y[1] for y in ex[t])
        for i,(a,b) in enumerate(sorted(ex[t])):
            if b-a>=80: own.write(">%s|%d\n%s\n"%(d["name"],i,fetch(inf[t][0],a,b)))
    else:
        k=1500 if d["kind"] in("cand","copy") else 150; a,b=d["tstart"]-k,d["tend"]+k; q=fetch(d["chrom"],a,b); q=q if d["strand"]=="+" else rc(q)
        g=[y for c in d["codons"] for y in c]; u,v=(0,0)
        if g: lo,hi=min(g),max(g)+1; u,v=(lo-a,hi-a) if d["strand"]=="+" else (b-hi,b-lo)
        put(d["name"],d["kind"],d["chrom"],d["strand"],[(a,b)],q,u,v); own.write(">%s|0\n%s\n"%(d["name"],fetch(d["chrom"],a,b)))
for t in ms:
    if inf[t][2] in names or inf[t][3]!="protein_coding": continue
    q,x=spl(t); put("cal:"+inf[t][2],"cal",inf[t][0],inf[t][1],x,q,*cdspos(t))
W.close();I.close();own.close(); print(dict(n))
w=open(O+"/rb/tx.fa","w"); m=open(O+"/rb/tx.tsv","w"); seen=set(); bp=0
for t in ex:                                           # only the 80 nt around each splice junction
    if len(ex[t])<2: continue
    q,x=spl(t); c,s,g=inf[t][:3]; o=0; z=x if s=="+" else x[::-1]; key=[]
    for i in range(len(z)-1):
        o+=z[i][1]-z[i][0]; a,b=max(0,o-60),min(len(q),o+60); k=(c,s,z[i],z[i+1],q[a:b])
        if (c,s,q[a:b],o) in seen or b-a<26: continue
        kk=(c,s,z[i][1] if s=="+" else z[i][0],z[i+1][0] if s=="+" else z[i+1][1],q[a:b])
        if kk in seen: continue
        seen.add(kk); nm="j%d"%len(seen); w.write(">%s\n%s\n"%(nm,q[a:b])); m.write("%s\t%s\t%s\t%d\t%d\t%s\t%d\n"%(nm,c,s,min(z[i][0],z[i+1][0]),max(z[i][1],z[i+1][1]),g,o-a)); bp+=b-a
w.close();m.close(); print("junctions",len(seen),"bp",bp)
