import random,subprocess as S,sys
random.seed(3); g="".join(random.choice("ACGT") for _ in range(9000000)); g=g[:5000000]+"N"*50+g[5000050:]
rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA")); R=[];tr=[]
for i in range(3000):
    L=random.randint(26,34); p=random.randrange(0,len(g)-L); q=list(g[p:p+L]); m=random.randint(0,3)
    if "N" in q: q=list("A"*L)
    for x in random.sample(range(L),m): q[x]=random.choice([b for b in "ACGT" if b!=q[x]])
    st=random.choice("+-"); q="".join(q); R.append(q if st=="+" else rc(q)); tr.append((p,st,m))
open("r.txt","w").write("\n".join(R)+"\n"); open("g.fa","w").write(">a\n"+"\n".join(g[i:i+60] for i in range(0,len(g),60))+"\n")
o=S.run(["./scan","r.txt","2","50","g.fa"],capture_output=True,text=True); H={}
for l in o.stdout.split("\n")[:-1]:
    a=l.split("\t"); H.setdefault(int(a[0]),set()).add((int(a[2]),a[3],int(a[4])))
ok=sum((t in H.get(i,())) for i,t in enumerate(tr) if t[2]<=2); n=sum(t[2]<=2 for t in tr); bad=sum((t in H.get(i,())) for i,t in enumerate(tr) if t[2]==3)
dup=len(o.stdout.split("\n"))-1-sum(map(len,H.values())); wrong=0
for i,h in H.items():
    for p,st,m in h:
        q=g[p:p+len(R[i])]; q=q if st=="+" else rc(q); wrong+=sum(x!=y for x,y in zip(q,R[i]))!=m
print("found",ok,"of",n,"; with 3 mismatches wrongly",bad,"; doubles",dup,"; wrong counts",wrong); assert ok>=n-2 and not bad and not dup and not wrong
