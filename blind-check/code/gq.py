import json,os,collections as C
D=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/data/"); V=json.load(open(D+"gq.json"))["data"]["region"]["variants"]
s=open(D+"seqs.fa").read().split(">")[1].split("\n")[1]; A=44284288
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
n=C.Counter();x=[]
for v in V:
    p,r,a=v["pos"],v["ref"],v["alt"]; i=p-A
    e,g=v["exome"],v["genome"]; ok=[z for z in(e,g) if z and not z["filters"] and z["ac"]]
    if not ok: n["filtered"]+=1; continue
    src="both" if len(ok)==2 else "exome" if ok[0] is e else "genome"
    if i<-1 or i>=1959: n["outside "+src]+=1; continue
    if len(r)==len(a)==1:
        assert s[i]==r; k=i//3*3; c=s[k:k+3]; d=c[:i%3]+a+c[i%3+1:]; t="syn" if CT[c]==CT[d] else "stop" if CT[d]=="*" else "mis"
        if CT[c]=="*": t="stoploss"
        if i<3: t="startloss"
    else: t="fs" if (len(a)-len(r))%3 else "inframe"
    n[t+" "+src]+=1; n[t]+=1
    if t in("stop","fs","startloss","stoploss"): x.append((t,p,r[:10],a[:10],i//3+1,[(q["ac"],q["an"],q["ac_hemi"]) for q in ok]))
for k in sorted(n): print(k,n[k])
for y in x: print(y)
an=C.Counter((bool(v["exome"]),bool(v["genome"])) for v in V); print("exome,genome",an); print("AN exome",sorted(v["exome"]["an"] for v in V if v["exome"])[-3:], "AN genome",sorted(v["genome"]["an"] for v in V if v["genome"])[-3:])
