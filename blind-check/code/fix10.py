import re
s=open("cml.py").read()
i=s.index('open("codeml.ctl","w").write("')+len('open("codeml.ctl","w").write("'); j=s.index('"%(',i); c=s[i:j]
c2="\\n".join(re.sub("^(\\w+)=",r"\1 = ",x) for x in c.split("\\n")); s=s[:i]+c2+s[j:]
a='    open("s.phy","w")'; assert s.count(a)==1
s=s.replace(a,'''    sn=lambda x:re.sub(r"([A-Z][a-z]+)_([a-z]{3})[a-z_]*(_X|_PAR)",r"\\1_\\2\\3",x); k0=len(seqs); seqs={sn(h):q for h,q in seqs.items()}; tree=sn(tree); assert len(seqs)==k0 and all(tree.count(h)==1 for h in seqs),"names"
'''+a)
a='; o=open("out").read()'; assert s.count(a)==1
s=s.replace(a,'''
    if not os.path.exists("out"): print("codeml said",r.returncode,r.stdout[-1500:],r.stderr[-500:],tree[:600]); sys.exit(3)
    o=open("out").read()''')
open("cml.py","w").write(s); print(c2)
sn=lambda x:re.sub(r"([A-Z][a-z]+)_([a-z]{3})[a-z_]*(_X|_PAR)",r"\1_\2\3",x)
print(sn("((Gorilla_gorilla_gorilla_X #1,Hippopotamus_amphibius_kiboko_X),Homo_sapiens_PAR,Trichechus_manatus_latirostris_PAR);"))
