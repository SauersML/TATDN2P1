import sys,re,subprocess as S
G,H,gtf=sys.argv[1:4]
def fa(f,r):
    return "".join(S.run(["samtools","faidx",f,r],capture_output=True,text=True,check=True).stdout.split("\n")[1:]).upper()
rc=lambda s:s[::-1].translate(str.maketrans("ACGTN","TGCAN"))
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
C={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
tr=lambda s:"".join(C.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
E={}
for l in open(gtf):
    a=l.rstrip("\n").split("\t")
    if a[2] in("exon","CDS","gene"):
        n=re.search('gene_name "([^"]+)"',a[8]).group(1); t=re.search('transcript_id "([^"]+)"',a[8]); t=t.group(1) if t else ""
        E.setdefault((n,t,a[2]),[]).append((a[0],int(a[3]),int(a[4]),a[6],a[8]))
par=None
for k,v in E.items():
    if k[0]=="TATDN2" and k[2]=="CDS" and "MANE_Select" in v[0][4]: par=k
v=E[par]; st=v[0][3]; v.sort(key=lambda x:x[1]); cds="".join(fa(G,"%s:%d-%d"%x[:3]) for x in v)
if st=="-": cds=rc(cds)
print("PARENT",par,st,len(cds),[x[:3] for x in v]); print(tr(cds)); open("par.fa","w").write(">TATDN2_CDS\n"+cds+"\n")
ex=sorted(E[(par[0],par[1],"exon")],key=lambda x:x[1]); m="".join(fa(G,"%s:%d-%d"%x[:3]) for x in ex); m=rc(m) if st=="-" else m
print("PARENT mRNA",len(m),"exons",len(ex)); open("mrna.fa","w").write(">TATDN2_mRNA\n"+m+"\n")
g=[v for k,v in E.items() if k[0]=="TATDN2P1" and k[2]=="gene"][0][0]; print("COPY",g)
A,Z=g[1]-3000,g[2]+3000
q=fa(G,"%s:%d-%d"%(g[0],A,Z)); q=q if g[3]=="+" else rc(q)
open("loc.fa","w").write(">loc %s:%d-%d %s\n%s\n"%(g[0],A,Z,g[3],q))
fmt="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send sstrand evalue bitscore"
print("== parent mRNA against locus (locus coordinates on the strand of the copy)")
print(S.run(["blastn","-task","blastn","-query","mrna.fa","-subject","loc.fa","-evalue","1e-5","-outfmt",fmt],capture_output=True,text=True).stdout)
def orfs(s):
    o=[]
    for f in range(3):
        a=f
        for i in range(f,len(s)-2,3):
            if C.get(s[i:i+3])=="*":
                m=next((j for j in range(a,i,3) if s[j:j+3]=="ATG"),None)
                if m is not None: o.append((i+3-m,m,i+3))
                a=i+3
    return sorted(o,reverse=True)
def coord(i): return A+i if g[3]=="+" else Z-i
print("== open frames, copy strand"); 
for L,a,b in orfs(q)[:6]: print(L,L//3-1,"aa",g[0],coord(a),coord(b-1),tr(q[a:b]))
print("== open frames, other strand"); r=rc(q)
for L,a,b in orfs(r)[:3]: print(L,L//3-1,"aa")
L,a,b=orfs(q)[0]; o=q[a:b]; open("orf.fa","w").write(">orf\n"+o+"\n"); print("ORF",o); print("up300",q[a-300:a]); print("down300",q[b:b+300])
print("== chm13 and hg38 whole genome hits of the ORF and of the parent mRNA")
for n,f in(("chm13",H),("hg38",G)):
    S.run(f"cut -f1 {f}.fai | grep -E '^chr([0-9]+|X|Y|M)$' > c.txt; samtools faidx {f} -r c.txt > g.fa",shell=True,check=True,executable="/bin/bash")
    S.run(["makeblastdb","-in","g.fa","-dbtype","nucl","-out",n],check=True,stdout=S.DEVNULL)
    for qf in("orf.fa","mrna.fa"):
        x=S.run(["blastn","-task","blastn","-query",qf,"-db",n,"-evalue","1e-10","-num_threads","2","-outfmt",fmt],capture_output=True,text=True).stdout
        print(n,qf); print("\n".join(x.split("\n")[:16]))
        if n=="chm13" and qf=="orf.fa":
            h=[l.split("\t") for l in x.split("\n") if "chrX" in l][0]; s,e=int(h[8]),int(h[9]); p=fa(H,"chrX:%d-%d"%(min(s,e)-3000,max(s,e)+3000)); p=rc(p) if s>e else p
            print("chm13 chrX longest frames",[(L,a,b) for L,a,b in orfs(p)[:3]]); L,a,b=orfs(p)[0]; print("same as hg38",p[a:b]==o,len(p[a:b])); print(tr(p[a:b]))
