# python entry.py SYSTEM_CELL NU:ND RS PARAMFILE : packs state + weights under entries/, runs the verifier's logpsi-check, writes log.txt
import sys,os,subprocess,json,numpy as np
c,u,rs,f=sys.argv[1:5]; n=tuple(int(v) for v in u.split(':')); nm=f"fcc_{sum(n)}_P_{n[0]}_{n[1]}_{rs}"; out='entries/'+nm; py=sys.executable
print(subprocess.run([py,'pack.py',f,u,rs,out],capture_output=True,text=True,check=True).stdout)
r=subprocess.run([py,'/home/claude/ext-verifier/op_verify.py','logpsi-check','--instance',out+'/instance.json','--state','jax:'+out+'/state.py:build','--params',out+'/params.npz','--configs',out+'/configs.npz'],capture_output=True,text=True); open(out+'/logpsi-check.txt','w').write(r.stdout[-3000:]); print(r.stdout[-600:],r.stderr[-600:])
