import gzip,json,os,glob
O="${MSI_SCRATCH}/blind-tatdn/"; free=0; bad=[]
for f in sorted(glob.glob(O+"evo/*.json.gz")):
    s=os.path.basename(f)[:-8]
    try: n=len(json.load(gzip.open(f,"rt")))
    except Exception as e: bad.append((s,repr(e)[:80])); continue
    x=O+"x/"+s+".fna.gz"
    if os.path.exists(x): free+=os.path.getsize(x); os.unlink(x)
for x in glob.glob(O+"evo/*.part"): print("part",x); os.unlink(x)
print("bad",bad,"freed MB",free//10**6); print("left",sorted(os.listdir(O+"x"))); print({f:os.path.getsize(O+"rb/"+f)//10**6 for f in os.listdir(O+"rb")}, os.path.getsize(O+"gn/exomes.tsv.gz")//10**6)
