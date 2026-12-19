# protein list for the spectrum search: all GENCODE v50 coding transcripts, the candidate, and the open pieces of the pseudogene panel as controls
import sys,gzip,json,re,collections as C
O=sys.argv[1]; G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"; GT="${MSI_SCRATCH}/genenew-selection/ref/gencode.v50.primary_assembly.annotation.gtf.gz"
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}; rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
by=C.defaultdict(dict)
for l in gzip.open(GT,"rt"):
    a=l.split("\t",8)
    if len(a)<9 or a[2]!="CDS" or 'transcript_type "protein_coding"' not in a[8]: continue
    t=re.search(r'transcript_id "([^"]+)"',a[8]).group(1); g=re.search(r'gene_name "([^"]+)"',a[8]); e=by[a[0]].setdefault(t,[a[6],g.group(1) if g else t,[],0]); e[2].append((int(a[3])-1,int(a[4]),int(a[7])))
P=C.defaultdict(list)
for d in json.load(open(O+"/ref/panel.json")):
    if d["kind"] in("cand","dead","few","copy"): P[d["chrom"]].append(d)
seen={}; w=open("db.fa","w"); n=C.Counter()
def chroms():
    nm=None;s=[]
    for l in open(G):
        if l[0]==">":
            if nm: yield nm,"".join(s)
            nm=l[1:].split()[0]; s=[]
        else: s.append(l.strip().upper())
    yield nm,"".join(s)
late=[]
for c,s in chroms():
    for t,(st,g,ex,_) in by.get(c,{}).items():
        ex.sort(reverse=st=="-"); q="".join(s[a:b] if st=="+" else rc(s[a:b]) for a,b,_ in ex)[ex[0][2]:]; p=tr(q).split("*")[0]
        if len(p)>=7 and p not in seen: seen[p]=1; w.write(">%s_%s\n%s\n"%(re.sub(r"\W","-",g),t,p)); n["coding"]+=1
    for d in P.get(c,[]):
        q="".join(s[x] if d["strand"]=="+" else rc(s[x]) for k in d["codons"] for x in k)
        for i,p in enumerate(x for x in tr(q).split("*") if len(x)>=50): late.append((d["kind"],d["name"],i,p))
for k,nm,i,p in late:
    if p in seen: continue
    seen[p]=1; w.write(">PS_%s_%s_%d\n%s\n"%(k,re.sub(r"\W","-",nm),i,p)); n[k]+=1
w.close(); print("proteins",dict(n)); print([ (x[1],len(x[3])) for x in late if x[0] in("cand","copy")])
