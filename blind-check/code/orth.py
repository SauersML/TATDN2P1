import json,os,subprocess as S,zipfile,re
B=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/"); D=B+"data/"
def get(u,o=None,post=None):
    c=["curl","-sS","-m","170","--retry","3",u]+(["-H","Content-Type: application/json","-d",json.dumps(post)] if post else [])+(["-o",o] if o else [])
    return S.run(c,capture_output=True,text=not o).stdout
W=[l.split("\t")[0].replace("_"," ") for l in open(B+"code/sp1.tsv")]+["Homo sapiens","Carlito syrichta","Otolemur garnettii","Propithecus coquereli","Sapajus apella","Cebus imitator","Colobus angolensis palliatus","Trachypithecus francoisi","Mandrillus leucophaeus","Cercocebus atys","Hylobates moloch","Tupaia chinensis","Trichechus manatus latirostris","Rhinopithecus bieti"]
R=[];tok=""
while True:
    d=json.loads(get("https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/9797/orthologs?page_size=500"+("&page_token="+tok if tok else ""))); R+=d.get("reports",[]); tok=d.get("next_page_token","")
    if not tok: break
print(len(R)); G={}
for r in R:
    g=r["gene"]; n=g.get("taxname","")
    if n in W: G[g["gene_id"]]=n
print(len(G),"missing",[w for w in W if w not in G.values()])
get("https://api.ncbi.nlm.nih.gov/datasets/v2/gene/download?filename=p.zip",D+"par.zip",dict(gene_ids=[int(x) for x in G],include_annotation_type=["FASTA_CDS"]))
z=zipfile.ZipFile(D+"par.zip"); f=[n for n in z.namelist() if n.endswith(".fna")]; print(f); t=z.read(f[0]).decode(); best={}
for x in t.split(">")[1:]:
    h,s=x.split("\n",1); s=s.replace("\n","").upper(); m=re.search(r"GeneID=(\d+)",h); g=m and m.group(1)
    if g in G and len(s)%3==0: best.setdefault(G[g],[]).append((h.split()[0],s))
ref=None
out=open(D+"parents.fa","w")
for n,v in best.items():
    v.sort(key=lambda x:(abs(len(x[1])-2283-3),x[0].startswith("X"))); h,s=v[0]; print(n,h,len(s),"isoforms",len(v)); out.write(">%s_PAR\n%s\n"%(n.replace(" ","_"),s))
