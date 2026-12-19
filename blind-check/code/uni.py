import os,hashlib,subprocess as S,json
B=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/data/"); p=open(B+"orf.pep.fa").read().split("\n")[1]
T=[]
for i in range(256):
    r=i
    for _ in range(8): r=(r>>1)^0xD800000000000000 if r&1 else r>>1
    T.append(r)
c=0
for ch in p: c=T[(c^ord(ch))&255]^(c>>8)
m=hashlib.md5(p.encode()).hexdigest().upper(); print(len(p),"%016X"%c,m)
for q in("checksum:%016X"%c,"checksum:"+m):
    r=S.run(["curl","-sS","-m","60","-G","https://rest.uniprot.org/uniparc/search","--data-urlencode","query="+q,"--data-urlencode","format=tsv","--data-urlencode","fields=upi,organism,accession,protein,gene,length"],capture_output=True,text=True).stdout; print(q,r[:1500])
