import json,subprocess as S
def g(u):
    r=S.run(["curl","-sS","-L","-m","100","-H","Accept: application/json","https://www.encodeproject.org"+u],capture_output=True,text=True).stdout
    try: return json.loads(r)
    except Exception: return {}
for e in("ENCSR619EZG","ENCSR611DJQ","ENCSR866ODX","ENCSR978QUT","ENCSR210NKB"):
    d=g(f"/search/?type=File&dataset=/experiments/{e}/&status=released&assembly=GRCh38&file_format=bed&format=json&limit=60&frame=object")
    for f in d.get("@graph",[]):
        if f.get("preferred_default") or "FDR" in f["output_type"] or f["output_type"]=="peaks": print(e,f["accession"],f["output_type"],f["file_size"],f.get("s3_uri"),f.get("preferred_default"))
for e in("ENCSR819LQD","ENCSR966PBL","ENCSR292ZNO","ENCSR336XVG"):
    d=g(f"/experiments/{e}/?format=json"); print(e,d.get("biosample_summary"),[ (f["accession"],f["file_format"],f["output_type"],f["file_size"],f.get("s3_uri")) for f in d.get("files",[]) if f["file_format"]=="bam" and "alignments" in f["output_type"] and "unfiltered" not in f["output_type"]][:4])
