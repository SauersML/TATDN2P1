import subprocess as S,re,os,sys,time
B=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/"); os.makedirs(B+"data",exist_ok=True)
t=S.run([os.path.expanduser("~/agent-scratch/bio-claude/m"),"cat ${MSI_SCRATCH}/blind-tatdn/ref/orf.fa ${MSI_SCRATCH}/blind-tatdn/ref/par.fa"],capture_output=True,text=True).stdout
open(B+"data/seqs.fa","w").write(t); orf=t.split(">")[1].split("\n")[1]
A="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; b="TCAG"; C={x+y+z:A[16*i+4*j+k] for i,x in enumerate(b) for j,y in enumerate(b) for k,z in enumerate(b)}
aa="".join(C[orf[i:i+3]] for i in range(0,len(orf)-3,3)); open(B+"data/orf.pep.fa","w").write(">orf\n"+aa+"\n"); print(len(orf),len(aa))
def put(prog,db,q,ent,extra=()):
    c=["curl","-sS","-m","100","https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi","--data-urlencode","CMD=Put","--data-urlencode","PROGRAM="+prog,"--data-urlencode","DATABASE="+db,"--data-urlencode","QUERY="+q,"--data-urlencode","HITLIST_SIZE=500","--data-urlencode","EXPECT=1e-10","--data-urlencode","TOOL=blast"]
    if ent: c+=["--data-urlencode","ENTREZ_QUERY="+ent]
    for e in extra: c+=["--data-urlencode",e]
    r=S.run(c,capture_output=True,text=True).stdout; m=re.search(r"RID = (\S+)",r); e=re.search(r"RTOE = (\d+)",r); print(prog,db,ent,m and m.group(1),e and e.group(1)); time.sleep(12)
put("blastp","nr",aa,"")
put("blastn","refseq_genomes",orf,"Primates[Organism]",["WORD_SIZE=11","FILTER=F"])
put("blastn","refseq_genomes",orf,"Mammalia[Organism] NOT Primates[Organism]",["WORD_SIZE=11","FILTER=F","MATCH_SCORES=2,-3","GAPCOSTS=5 2"])
