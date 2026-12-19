import json
f="${MSI_SCRATCH}/blind-tatdn/ref/panel.json"; P=json.load(open(f)); Q=[];s=set()
for d in P:
    if d["name"] in s: print("dropped",d["name"],d["kind"],d["chrom"]); continue
    s.add(d["name"]); Q.append(d)
json.dump(Q,open(f,"w")); print(len(P),len(Q),Q[0]["name"],Q[0]["kind"])
