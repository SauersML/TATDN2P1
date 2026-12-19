import re,os,ast
D=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/data/")
B="TCAG";AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CT={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
tr=lambda s:"".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
hum=open(D+"seqs.fa").read().split(">")[1].split("\n")[1]; S={}
for x in open(D+"logs.txt").read().split("#")[1:]:
    L=x.strip().split("\n"); n=L[0]
    m=[l for l in L if re.match(r"\d+ \d+ gaps",l)]; t=[l for l in L[1:] if re.fullmatch("[ACGTN-]{800,}",l)]
    if not m or not t: print(n,"no copy found:",L[-1][:90]); continue
    a=re.match(r"(\d+) (\d+) gaps (\[.*\]) ins (\[.*\])",m[0]); ins=ast.literal_eval(a.group(4)); t=t[0]; q=["x"]*len(t)
    for p,k in ins:
        for i in range(p,p+k): q[i]="-"
    # coordinates of the human sequence
    pos=[];c=-60
    for z in q:
        pos.append(None if z=="-" else c); c+=z!="-"
    lo=next(i for i,p in enumerate(pos) if p==0); hi=next((i for i,p in enumerate(pos) if p==1958),None)
    if hi is None: print(n,'alignment line cut at',pos[-1]); continue
    cod={p:t[i] for i,p in enumerate(pos) if p is not None and 0<=p<1959}
    sub=t[lo:hi+1]; diff=0;ev=[];off={}
    for i in range(lo,hi+1):
        if pos[i] is None: diff+=1
        elif t[i]=="-": diff-=1
        if pos[i] is not None: off[pos[i]]=diff
    for g in re.finditer("-+",t[lo:hi+1]): ev.append(("del",len(g.group()),pos[lo+g.start()]//3+1))
    for p,k in ins:
        if lo<p<=hi: ev.append(("ins",k,(pos[p-1] or 0)//3+1))
    st=[];oof=0;n0=0;same=0;al=0
    for k in range(653):
        z="".join(cod[3*k+j] for j in range(3))
        if "-" in z: continue
        al+=1
        if off[3*k+1]%3: oof+=1
        elif CT.get(z)=="*" and k<652: st.append(k+1)
    raw=sub.replace("-",""); s=(t[lo:]).replace("-",""); id_=sum(cod[p]==hum[p] for p in range(1959))/sum(cod[p]!="-" for p in range(1959))
    # own longest frame from any ATG within 30 codons
    full=t.replace("-",""); best=0
    for f in range(3):
        a0=None
        for i in range(f,len(full)-2,3):
            c=full[i:i+3]
            if c=="ATG" and a0 is None: a0=i
            if CT.get(c)=="*":
                if a0 is not None: best=max(best,(i-a0)//3)
                a0=None
        if a0 is not None: best=max(best,(len(full)-a0)//3)
    fs=[e for e in ev if e[1]%3]; print("%-30s id %.3f aligned %3d start %s stop %s | early stops %s | frameshifts %s | in-frame %d | out of frame %d | longest frame %d"%(n,id_,al,"".join(cod[j] for j in range(3)),"".join(cod[1956+j] for j in range(3)),st[:6] if len(st)<7 else "%d, first %d"%(len(st),st[0]),fs[:6],len(ev)-len(fs),oof,best))
    S[n]=(t,ins)
