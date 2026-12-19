# where does translation of the candidate start? P-sites by frame around the start, uniqueness of every 29-mer, conservation of each ATG, reading frames before it
import sys,gzip,json,os,subprocess as S,collections as C
O=sys.argv[1]; R=O+"/rb/"; G="${MSI_HOME}/bio/transsplice/ref/GRCh38.fa"
DS=[d for d in("D1","D2","D3") if os.path.exists(R+d+".json.gz")]; J={d:json.load(gzip.open(R+d+".json.gz","rt"))["E"].get("TATDN2P1",[]) for d in DS}
q=None
for l in open(R+"targets.fa"):
    if l[0]==">": on=l[1:].split()[0]=="TATDN2P1"; q="" if on and q is None else q
    elif on: q+=l.strip().upper()
a=next(l.rstrip("\n").split("\t") for l in open(R+"targets.tsv") if l.startswith("TATDN2P1\t")); u,v=int(a[6]),int(a[7]); x0=min(int(y.split("-")[0]) for y in a[4].split(",")); print("target",a[4],"length",len(q),"frame from",u,"to",v,q[u:u+3],q[v-3:v])
k=29; open("w.txt","w").write("".join(q[i:i+k]+"\n" for i in range(len(q)-k+1))); best=[3]*(len(q)-k+1)
P=S.Popen([R+"scan","w.txt","2","20",G],stdout=S.PIPE,text=True)
for l in P.stdout:
    i,c,p,st,mm=l.split("\t"); i=int(i); mm=int(mm); p=int(p)
    if c=="chrX" and x0-60<=p<=x0+len(q)+60: continue
    best[i]=min(best[i],mm)
if P.wait(): sys.exit("scan failed")
uni=lambda i,j: round(sum(best[y]>=2 for y in range(max(0,i-12),min(len(best),j-12)))/max(1,j-i),2)
ps=C.Counter();al=C.Counter()
for d in DS:
    for p,L,n,mm,b,cl,st,off,_,w in J[d]:
        if st=="-": continue
        if cl=="strict": ps[p+off]+=n
        if cl in("strict","loose") or b==mm: al[p+off]+=n
fr=lambda i,j,z=ps:[sum(z[y] for y in range(i,j) if (y-u)%3==f) for f in range(3)]
print("donors",DS,"P-sites in frame",fr(u,v)); print("by 20 codons from the start: frame 0,1,2 strict | share of unique 29-mers")
for i in range(-10,34): 
    s=u+60*i
    if s>=0 and s<v: print("codon",20*i+1,"position",x0+s+1,fr(s,min(v,s+60)),uni(s,min(v,s+60)))
A=json.load(open(O+"/cml/aln.json"))["X"]; h=A["Homo_sapiens"]; near={"Homo_sapiens"}
print("== every ATG in frame up to codon 200: context, species with ATG there, P-sites in frame before it since the previous ATG")
prev=u
for i in range(200):
    if q[u+3*i:u+3*i+3]=="ATG":
        y=u+3*i; sp=[s for s in A if A[s][i]=="ATG"]; print("codon",i+1,"chrX",x0+y+1,q[y-6:y].lower()+q[y:y+4],"ATG in",len(sp),"of",len(A),"aligned",sum(A[s][i]!="---" for s in A),"P-sites before",fr(prev,y),"peak at it",[ps[y+z] for z in range(-3,7)]); prev=y
print("  without ATG at the first:",[s for s in A if A[s][0]!="ATG"])
st=[i for i in range(u%3,u,3) if q[i:i+3] in("TAA","TAG","TGA")]; print("last stop in frame before the start, codons before it",(u-st[-1])//3 if st else None)
print("== ATG frames before the start (at least 8 codons)")
for i in range(0,u):
    if q[i:i+3]!="ATG": continue
    e=next((j for j in range(i,len(q)-2,3) if q[j:j+3] in("TAA","TAG","TGA")),None)
    if e and (e-i)//3>=8: print("start",i-u,"stop",e-u,"codons",(e-i)//3,q[max(0,i-6):i].lower()+q[i:i+4],"frame",(i-u)%3,"P-sites by own frame",[sum(ps[y] for y in range(i,min(e,u)) if (y-i)%3==f) for f in range(3)],"unique",uni(i,e))
print("P-sites before the start by position (>=3)",[(y-u,n) for y,n in sorted(ps.items()) if y<u and n>=3])
print("P-sites after the stop",[(y-v,n) for y,n in sorted(ps.items()) if y>=v])
