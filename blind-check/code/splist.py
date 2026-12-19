import os
B=os.path.expanduser("~/agent-scratch/bio-claude/")
W="""Pan_troglodytes Pan_paniscus Gorilla_gorilla_gorilla Pongo_abelii Pongo_pygmaeus Symphalangus_syndactylus Nomascus_leucogenys Macaca_mulatta Macaca_fascicularis Macaca_nemestrina Papio_anubis Theropithecus_gelada
Chlorocebus_sabaeus Rhinopithecus_roxellana Piliocolobus_tephrosceles Callithrix_jacchus Saimiri_boliviensis Aotus_nancymaae Microcebus_murinus Lemur_catta Eulemur_rufifrons Nycticebus_coucang Cynocephalus_volans Oryctolagus_cuniculus Mus_musculus Rattus_norvegicus
Castor_canadensis Marmota_flaviventris Canis_lupus_familiaris Felis_catus Equus_caballus Bos_taurus Sus_scrofa Hippopotamus_amphibius_kiboko Rhinolophus_ferrumequinum Phyllostomus_discolor Manis_pentadactyla Erinaceus_europaeus Loxodonta_africana Dasypus_novemcinctus Choloepus_didactylus Monodelphis_domestica""".split()
D={}
for l in open(B+"ideas/idea-fossil/code/species.tsv"):
    a=l.rstrip("\n").split("\t"); D[a[0]]=(a[1],a[3])
D.setdefault("Mus_musculus",("GCF_000001635.27","https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/"))
print("missing",[w for w in W if w not in D])
open(B+"valid/blind-tatdn/code/sp1.tsv","w").write("".join("%s\t%s\t%s\n"%(w,*D[w]) for w in W if w in D))
