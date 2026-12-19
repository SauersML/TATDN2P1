# the whole rule of part 2 for every control element: whole frame in >= 80 % of simians, and dN/dS under 1 (p < 0.001, upper limit < 0.8)
import sys,json,collections as C
O=sys.argv[1]; s=open("evoana.py").read(); a0=sys.argv; sys.argv=["x",O]; exec(s.split("cand=P[0]; tab={}")[0]); sys.argv=a0; cand=P[0]
i=s.index("prim=[s for s in SP"); exec(s[i:s.index('print("candidate",sh(cand))')])
W=json.load(open(O+"/evo/omega.json")); om={k:{x[0]:x for x in v} for k,v in W.items()}
single={d["name"] for d in P if d["kind"]=="single" or d["kind"]=="living" and d.get("single")}
for label in("simians","all"):
    for k,f in(("LIVING",lambda d:d["kind"]=="living"),("SINGLE",lambda d:d["name"] in single),("DEAD",lambda d:d["kind"]=="dead"),("FEW",lambda d:d["kind"]=="few")):
        n=C.Counter(); names=[]
        for d in P:
            if not f(d): continue
            r=sh(d); x=om[label].get(d["name"])
            if not r or not x or x[4] is None: n["not measurable"]+=1; continue
            w=r[0]>=.8; n["measured"]+=1; n["whole"]+=w; n["dN/dS"]+=bool(x[8]); n["both"]+=bool(w and x[8]); n["whole and dN/dS <= 0.75"]+=bool(w and x[4]<=.75)
            if w and k=="DEAD": names.append((d["name"],r,x[2:]))
        print(label,k,dict(n),names)
