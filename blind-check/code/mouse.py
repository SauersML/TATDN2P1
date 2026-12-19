import json,subprocess as S,time
def q(term,o="Mus musculus"):
    d=json.loads(S.run(["curl","-sS","-m","60","-G","https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi","--data-urlencode","db=gene","--data-urlencode","term="+term,"--data-urlencode","retmax=50","--data-urlencode","retmode=json"],capture_output=True,text=True).stdout)["esearchresult"]["idlist"]; time.sleep(1)
    if not d: print(term,"none"); return
    r=json.loads(S.run(["curl","-sS","-m","90","https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi","-d","db=gene&retmode=json&id="+",".join(d)],capture_output=True,text=True).stdout)["result"]; time.sleep(1)
    for u in r["uids"]:
        x=r[u]; g=(x.get("genomicinfo") or [{}])[0]; print(u,x["name"],"|",x["description"],"|",x.get("chromosome"),g.get("chrstart"),g.get("chrstop"),g.get("exoncount"),"|",x.get("otheraliases"),"|",x.get("summary","")[:200])
q("Mus musculus[orgn] AND X[CHR] AND 17100000:17140000[CHRPOS] AND alive[prop]")
q("Rattus norvegicus[orgn] AND Tatdn2l1[sym]")
q("Homo sapiens[orgn] AND X[CHR] AND 44200000:44400000[CHRPOS] AND alive[prop]")
