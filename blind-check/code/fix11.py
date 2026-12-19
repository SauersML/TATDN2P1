s=open("cml.py").read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a); s=s.replace(a,b)
r("fix=int(fix)","fix=float(fix)")
r('%(2 if lb else 0,fix,"1" if fix else "0.4",1)','%(2 if lb else 0,fix>0,"%g"%fix if fix else "0.4",1)')
open("cml.py","w").write(s)
s=open("evo3.py").read()
i=s.index("def root(t):"); j=s.index("def leaves(t)"); s=s[:i]+s[j:]
r('hs={"Homo_sapiens"}; sim=find(tree,hs|{s for s in obs if s in ORD[11:15]}); cat=find(tree,hs|{s for s in obs if s in ORD[7:12]})','''def reroot(t,A):
    """root in the middle of the branch that parts the leaves A from the others"""
    adj=C.defaultdict(list); name={}
    def add(n):
        name[id(n)]=n[0]
        for c in n[1]: adj[id(n)].append((id(c),c[2])); adj[id(c)].append((id(n),c[2])); add(c)
    add(t); hold.append(t)
    def side(x,frm): return {name[x]} if len(adj[x])==1 else set().union(*(side(y,x) for y,_ in adj[x] if y!=frm))
    def build(x,frm,b): return [name[x] if len(adj[x])==1 else "",[build(y,x,z) for y,z in adj[x] if y!=frm],b]
    for x in list(adj):
        for y,b in adj[x]:
            if side(y,x)==A: return ["",[build(y,x,b/2),build(x,y,b/2)],0]
    raise SystemExit("no branch parts "+str(A))
hold=[]; hs={"Homo_sapiens"}; here=set(obs)|hs; prim_=set(ORD[:19])|hs|set(ORD[19:24])
sub=lambda K: prune(parse(open(O+"/evo/neutral.nwk").read().strip()),K)
tree=reroot(sub(here),here-prim_); sim=reroot(sub(here&(set(ORD[:15])|hs)),here&set(ORD[12:15])); cat=reroot(sub(here&(set(ORD[:12])|hs)),here&set(ORD[7:12]))
print("root of all: ",[len(leaves(c)) for c in tree[1]],"simians",[sorted(leaves(c)) for c in sim[1]],"catarrhines",[len(leaves(c)) for c in cat[1]])''')
r('    test("all placentals, start "+nm,tree,st); test(','    test("all with the copy, start "+nm,tree,st); test(')
open("evo3.py","w").write(s)
