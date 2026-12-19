import json,subprocess as S,os,time
D=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/data/")
def q(term):
    return json.loads(S.run(["curl","-sS","-m","60","-G","https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi","--data-urlencode","db=gene","--data-urlencode","term="+term,"--data-urlencode","retmax=500","--data-urlencode","retmode=json"],capture_output=True,text=True).stdout)["esearchresult"]["idlist"]
ids=set(q('TATDN2[All Fields] AND X[CHR]')); time.sleep(1); ids|=set(q('Tatdn2l1[All Fields] OR "TATDN2 like"[All Fields] OR "TATDN2-like"[All Fields]')); time.sleep(1); ids=sorted(ids); R=[]
for i in range(0,len(ids),100):
    r=json.loads(S.run(["curl","-sS","-m","90","https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi","-d","db=gene&retmode=json&id="+",".join(ids[i:i+100])],capture_output=True,text=True).stdout).get("result",{}); time.sleep(1)
    for u in r.get("uids",[]):
        x=r[u]; g=(x.get("genomicinfo") or [{}])[0]; R.append((x["organism"]["scientificname"],x["name"],x["description"],x.get("chromosome"),g.get("chrstart"),g.get("exoncount")))
R.sort(key=str); open(D+"genes_x.tsv","w").write("".join("\t".join(map(str,x))+"\n" for x in R)); print(len(R))
P="Homo Pan Gorilla Pongo Symph Nomasc Hylob Macaca Papio Thero Chloro Pilioc Colob Rhinop Trachy Mandr Cerco Callith Saimiri Aotus Cebus Sapaj Carlito Microc Lemur Nyct Otol Propi Eulem Mus_ Rattus Mus".split()
for x in R:
    if any(x[0].startswith(p.replace("_"," ")) for p in P): print(x)
print("coding",sum("pseudo" not in x[2] for x in R),"pseudogene",sum("pseudo" in x[2] for x in R))
