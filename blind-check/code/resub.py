import os,subprocess as S
B=os.path.expanduser("~/agent-scratch/bio-claude/"); K=B+"valid/blind-tatdn/code/"
for t in("4087","4090","4098","4251","4259"): print(S.run(["python3","-E",B+"pool/state.py",t,"--stop"],capture_output=True,text=True).stdout.split("\n")[0])
W=" ".join(open(K+f"who_{i}.txt").read() for i in(1,2,3,4,5)).split(); W=[w for w in W if w!="Aotus_nancymaae"]; W.sort(key=lambda w:0 if w in("Pan_troglodytes","Macaca_mulatta","Callithrix_jacchus","Microcebus_murinus","Mus_musculus","Canis_lupus_familiaris","Loxodonta_africana","Gorilla_gorilla_gorilla") else 1)
import tempfile
for i in range(0,len(W),2):
    f=K+f"who_p{i//2:02d}.txt"; open(f,"w").write(" ".join(W[i:i+2])+"\n")
    r=S.run(["python3","-E",B+"pool/put.py",K+"evo.sh","--cpus","1","--mem","4","--hours","0.6","--with",K+"evo.py",f,"--as","blind-tatdn"],capture_output=True,text=True); print(W[i:i+2],r.stdout.split("\n")[0],r.stderr[-200:])
