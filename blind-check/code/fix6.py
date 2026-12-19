import os
d=os.path.expanduser("~/agent-scratch/bio-claude/valid/blind-tatdn/code/"); s=open(d+"evo.py").read()
a='S.run(["blastn","-task"'; i=s.index(a); j=s.index("\n",i); L=s[i:j]
s=s[:i]+'for k in range(4):\n    try: '+L+'; break\n    except S.CalledProcessError as x: print("blastn died",k,x.returncode,S.run("df -h . | tail -1; ls -la h.tsv",shell=True,capture_output=True,text=True).stdout); import time; time.sleep(30)\nelse: sys.exit(5)'+s[j:]
open(d+"evo.py","w").write(s)
