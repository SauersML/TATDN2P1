# neutral tree and indel rate from the dead copies of chrX; simulation of a dead copy with the frame of the candidate
import sys,gzip,json,os,re,math,random,subprocess as S,collections as C
O=sys.argv[1]; src=open("evoana.py").read().split("cand=P[0]; tab={}")[0]; sys.argv=["x",O]; exec(src)
TREE="((((((((((((Pan_troglodytes,Pan_paniscus),Homo_sapiens),Gorilla_gorilla_gorilla),(Pongo_abelii,Pongo_pygmaeus)),(Symphalangus_syndactylus,Nomascus_leucogenys)),((((Macaca_mulatta,Macaca_nemestrina),Papio_anubis),Chlorocebus_sabaeus),Piliocolobus_tephrosceles)),((Callithrix_jacchus,Aotus_nancymaae),Saimiri_boliviensis)),((Microcebus_murinus,Lemur_catta),Nycticebus_coucang)),Cynocephalus_volans),(Oryctolagus_cuniculus,(((Mus_musculus,Rattus_norvegicus),Castor_canadensis),Marmota_flaviventris))),((((((Canis_lupus_familiaris,Felis_catus),Manis_pentadactyla),Equus_caballus),((Bos_taurus,Hippopotamus_amphibius_kiboko),Sus_scrofa)),(Rhinolophus_ferrumequinum,Phyllostomus_discolor)),Erinaceus_europaeus)),(Loxodonta_africana,(Dasypus_novemcinctus,Choloepus_didactylus)));"
def parse(s):
    pos=[0]
    def node():
        if s[pos[0]]=="(":
            ch=[];pos[0]+=1
            while True:
                ch.append(node())
                c=s[pos[0]]; pos[0]+=1
                if c==")": break
            m=re.match(r"[^,():;]*(?::([0-9.eE+-]+))?",s[pos[0]:]); pos[0]+=m.end(); return ["",ch,float(m.group(1) or 0)]
        m=re.match(r"([^,():;]+)(?::([0-9.eE+-]+))?",s[pos[0]:]); pos[0]+=m.end(); return [m.group(1),[],float(m.group(2) or 0)]
    return node()
def prune(t,keep):
    if not t[1]: return t if t[0] in keep else None
    ch=[x for x in(prune(c,keep) for c in t[1]) if x]
    if not ch: return None
    if len(ch)==1: ch[0][2]+=t[2]; return ch[0]
    return [t[0],ch,t[2]]
nwk=lambda t,b=1:(("("+",".join(nwk(c,b) for c in t[1])+")") if t[1] else t[0])+((":%g"%t[2]) if b else "")
MINSP=[s for s in SP if s in TREE]; keep=set(MINSP)|{"Homo_sapiens"}
if not os.path.exists(O+"/evo/neutral.nwk") or "redo" in sys.argv:
    M={s:[] for s in keep}; ind=C.defaultdict(lambda:[0,0,0]); nsite=0
    for d in P:
        if d["kind"]!="dead": continue
        L={s:look(d,E[s][d["name"]]) for s in MINSP if d["name"] in E[s] and E[s][d["name"]]["score"]>1.05*E[s][d["name"]]["second"]}
        L={s:x for s,x in L.items() if sum(y!="-" for y in x[0].values())>.6*3*len(d["codons"])}
        if len(L)<6: continue
        g=sorted({x for c in d["codons"] for x in c}); hb=next(iter(L.values()))[1]
        H={}
        for s,(T,Hh,_,ev) in L.items():
            H.update(Hh); n=len(T); ind[s][0]+=n
            for e in ev:
                if e[0]!="miss": ind[s][1 if e[1]%3 else 2]+=1
        nsite+=len(g)
        for s in keep: M[s].append("".join((H.get(x,"N") if s=="Homo_sapiens" else L[s][0].get(x,"-") if s in L else "-") for x in g))
    open("n.fa","w").write("".join(">%s\n%s\n"%(s,"".join(v)) for s,v in M.items())); t=prune(parse(TREE),keep); open("n.nwk","w").write(nwk(t,0)+";\n")
    print("neutral sites",nsite); S.run(["iqtree2","-s","n.fa","-te","n.nwk","-m","GTR+G4","-T",os.environ.get("CPUS","2"),"--prefix","n","-quiet"],check=True)
    tr=open("n.treefile").read().strip(); log=open("n.iqtree").read(); print(tr); print("\n".join(l for l in log.split("\n") if re.search(r"^\s+(A-C|A-G|A-T|C-G|C-T|G-T):|pi\(",l)))
    import shutil; shutil.copy("n.treefile",O+"/evo/neutral.nwk"); shutil.copy("n.iqtree",O+"/evo/neutral.iqtree"); json.dump(ind,open(O+"/evo/indel.json","w"))
