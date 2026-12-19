import csv,sys,re,collections as C
O=sys.argv[1]; db={}
for l in open("db.fa"):
    if l[0]==">": h=l[1:].strip()
    else: db[h]=l.strip()
real="#".join(v for k,v in db.items() if not k.startswith("PS_")).replace("I","L"); best={}; psm=C.Counter(); dec=[]; top=C.Counter(); files=set()
for r in csv.DictReader(open("out/results.sage.tsv"),delimiter="\t"):
    files.add(r["filename"]); pr=r["proteins"].split(";"); q=float(r["peptide_q"]); sc=float(r["sage_discriminant_score"]); lab=r["label"]
    if float(r["spectrum_q"])<=.01 and lab=="1": psm["psm"]+=1
    ps=all(x.replace("rev_","").startswith("PS_") for x in pr)
    if lab=="1" and q<=.01 and not ps: top["peptides of coding genes"]+=0; best.setdefault(("real",r["peptide"]),sc)
    if ps:
        b=re.sub(r"\[[^\]]*\]-?","",r["peptide"])
        if lab=="1" and b.replace("I","L") in real: continue
        k=(lab,b)
        if k not in dec: dec.append(k)
        o=best.get(("ps",)+k)
        if o is None or sc>o[0]: best[("ps",)+k]=(sc,q,float(r["spectrum_q"]),r["proteins"],r["filename"],r["scannr"],r["matched_peaks"],r["longest_b"],r["longest_y"],r["hyperscore"],r["delta_next"],r["charge"],r["precursor_ppm"] if "precursor_ppm" in r else r.get("expmass"))
rl=[v for k,v in best.items() if k[0]=="real"]; print("runs",len(files),"PSMs at 1 %",psm["psm"],"peptides of coding genes at 1 %",len(rl),"lowest score",min(rl) if rl else None)
x=sorted(((v,k) for k,v in best.items() if k[0]=="ps"),reverse=True); kind=lambda v:C.Counter(p.replace("rev_","").split("_")[1] for p in v[3].split(";")).most_common(1)[0][0]
for cut in(.01,.05): print("only in the panel, peptide q <=",cut,"targets by kind",dict(C.Counter(kind(v) for v,k in x if k[1]=="1" and v[1]<=cut)),"decoys at the same scores",sum(1 for v,k in x if k[1]!="1" and v[0]>=min([y[0] for y,z in x if z[1]=="1" and y[1]<=cut] or [9e9])))
print("== candidate and copies, best spectra of every peptide")
for v,k in x:
    if k[1]=="1" and re.search("TATDN2P",v[3]): print(k[2],v)
print("== best 25 of the panel")
for v,k in x[:25]: print(k[1],k[2],v[:4],v[6:10])
