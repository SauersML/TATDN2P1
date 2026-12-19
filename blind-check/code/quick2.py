import io,contextlib,math,itertools,os
C=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/")
with contextlib.redirect_stdout(io.StringIO()): exec(open(C+"quick.py").read())
def cods(n):
    if n=="Homo": return [hum[i:i+3] for i in range(0,1956,3)]
    t,ins=S[n]; q=["x"]*len(t)
    for p,k in ins:
        for i in range(p,p+k): q[i]="-"
    c=-60;d={}
    for i,z in enumerate(q):
        if z!="-":
            d[c]=t[i]; c+=1
    return ["".join(d.get(3*k+j,"-") for j in range(3)) for k in range(652)]
def ng(A,B_):
    Sx=N=sd=nd=0
    for a,b in zip(A,B_):
        if a not in CT or b not in CT or "*" in(CT[a],CT[b]): continue
        for k in(a,b):
            for j in range(3):
                z=[CT[k[:j]+y+k[j+1:]] for y in "ACGT" if y!=k[j]]; s=sum(q==CT[k] for q in z)/3; Sx+=s/2; N+=(1-s)/2
        df=[j for j in range(3) if a[j]!=b[j]]; ps=[]
        for o in itertools.permutations(df):
            x=a;s=m=0;ok=1
            for j in o:
                y=x[:j]+b[j]+x[j+1:]
                if CT[y]=="*": ok=0;break
                s+=CT[x]==CT[y]; m+=CT[x]!=CT[y]; x=y
            if ok: ps.append((s,m))
        if df and ps: sd+=sum(p[0] for p in ps)/len(ps); nd+=sum(p[1] for p in ps)/len(ps)
    jc=lambda p:-.75*math.log(1-4*p/3)
    return jc(nd/N),jc(sd/Sx),nd,sd,N,Sx
L=["Homo","Pan_paniscus","Pongo_abelii","Nomascus_leucogenys","Symphalangus_syndactylus","Macaca_mulatta","Papio_anubis","Chlorocebus_sabaeus","Callithrix_jacchus","Saimiri_boliviensis"]; Q={n:cods(n) for n in L}
for a,b in [("Homo",x) for x in L[1:]]+[("Pan_paniscus","Pongo_abelii"),("Macaca_mulatta","Callithrix_jacchus"),("Callithrix_jacchus","Saimiri_boliviensis"),("Macaca_mulatta","Papio_anubis")]:
    dn,ds,nd,sd,N,Sx=ng(Q[a],Q[b]); print("%-14s %-26s dN %.4f dS %.4f ratio %.2f  (nonsyn %.0f of %.0f, syn %.0f of %.0f)"%(a,b,dn,ds,dn/ds if ds else 9,nd,N,sd,Sx))
