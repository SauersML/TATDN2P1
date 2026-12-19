s=open("scan.c").read(); a="if(key(e[j].v,p)!=k)continue;"; assert s.count(a)==1
s=s.replace(a,a+"if(cnt[(size_t)e[j].id*(M+1)]>=cap)continue;"); open("scan.c","w").write(s)
s=open("ribo.py").read(); a='S.Popen([R+"scan"'; assert s.count(a)==1; s=s.replace(a,'S.Popen(["./scan"'); a='    if P.wait(): sys.exit("scan failed on "+k)'; assert s.count(a)==1
s=s.replace(a,a+'\n    print(k,"done",time.strftime("%H:%M:%S"),flush=True)').replace("import sys,os,json","import time,sys,os,json"); open("ribo.py","w").write(s)
s=open("ribo.sh").read(); a="D=$(cat donor_*.txt)"; assert s.count(a)==1; s=s.replace(a,"gcc -O3 -march=native -fopenmp -o scan scan.c\n"+a); open("ribo.sh","w").write(s)
