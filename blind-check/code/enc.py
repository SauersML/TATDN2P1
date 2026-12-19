import json,subprocess as S
def g(u):
    r=S.run(["curl","-sS","-L","-m","100","-H","Accept: application/json","https://www.encodeproject.org"+u],capture_output=True,text=True).stdout
    try: return json.loads(r)
    except Exception: print("bad",u,r[:200]); return {}
for a in("RAMPAGE","CAGE","long read RNA-seq","polyA plus RNA-seq","total RNA-seq","DNase-seq","ATAC-seq","Histone ChIP-seq"):
    d=g("/search/?type=Experiment&status=released&biosample_ontology.term_name=testis&assay_title="+a.replace(" ","+").replace("+plus"," plus").replace(" ","+")+"&format=json&limit=30&frame=object")
    for e in d.get("@graph",[]): print(a,e["accession"],e.get("simple_biosample_summary","")[:60],e.get("target","") if isinstance(e.get("target",""),str) else "")
d=g("/search/?type=File&status=released&file_format=bam&output_type=alignments&assay_title=RAMPAGE&biosample_ontology.term_name=testis&assembly=GRCh38&format=json&limit=30&frame=object")
for f in d.get("@graph",[]): print(f["accession"],f["file_size"],f.get("s3_uri"),f.get("biological_replicates"),f.get("genome_annotation"))
d=g("/search/?type=File&status=released&assay_title=RAMPAGE&biosample_ontology.term_name=testis&assembly=GRCh38&format=json&limit=60&frame=object")
for f in d.get("@graph",[]): print(f["accession"],f["file_format"],f["output_type"],f["file_size"],f.get("s3_uri"),f.get("genome_annotation"))
