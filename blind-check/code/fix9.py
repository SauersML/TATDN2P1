import re
s=open("evo2.py").read(); i=s.index('TREE="')+6; j=s.index('"',i); t=s[i:j]; d=0
for k,c in enumerate(t):
    d+=(c=="(")-(c==")")
    if d==0 and k<len(t)-2: print("closes early at",k,t[k-40:k+40]); break
print("open",t.count("("),"close",t.count(")"))
new="((((((((((((Pan_troglodytes,Pan_paniscus),Homo_sapiens),Gorilla_gorilla_gorilla),(Pongo_abelii,Pongo_pygmaeus)),(Symphalangus_syndactylus,Nomascus_leucogenys)),((((Macaca_mulatta,Macaca_nemestrina),Papio_anubis),Chlorocebus_sabaeus),Piliocolobus_tephrosceles)),((Callithrix_jacchus,Aotus_nancymaae),Saimiri_boliviensis)),((Microcebus_murinus,Lemur_catta),Nycticebus_coucang)),Cynocephalus_volans),(Oryctolagus_cuniculus,(((Mus_musculus,Rattus_norvegicus),Castor_canadensis),Marmota_flaviventris))),((((((Canis_lupus_familiaris,Felis_catus),Manis_pentadactyla),Equus_caballus),((Bos_taurus,Hippopotamus_amphibius_kiboko),Sus_scrofa)),(Rhinolophus_ferrumequinum,Phyllostomus_discolor)),Erinaceus_europaeus)),(Loxodonta_africana,(Dasypus_novemcinctus,Choloepus_didactylus)));"
d=0
for k,c in enumerate(new):
    d+=(c=="(")-(c==")")
    if d==0 and c==")": print("new closes at",k,"of",len(new)); break
print("new",new.count("("),new.count(")"),"taxa",len(re.findall(r"[A-Z][a-z_]+",new)))
s=s[:i]+new+s[j:]
a="MINSP=[s for s in SP]; keep=set(MINSP)"; assert s.count(a)==1
s=s.replace(a,"MINSP=[s for s in SP if s in TREE]; keep=set(MINSP)"); open("evo2.py","w").write(s)
