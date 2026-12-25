"""the program's contraction against the older code: tseam.py state gates.pt"""
import sys,time,pickle,resource; ARG=sys.argv[1:]; sys.path.insert(0,'/home/user/kag'); import numpy as np, torch
ns={}; exec('import numpy as np, math, time, sys, itertools\nimport mpmath as mp\nfrom functools import lru_cache\nROWS=6\n'+''.join(open(f'/home/user/ss/run/trusted{i}.txt').read()+'\n' for i in (1,2,3)),ns)
t0=time.time(); say=lambda *a: print(*a,f'{time.time()-t0:.1f}s',flush=True); S=pickle.load(open(ARG[0],'rb'))[0]; p=torch.stack(list(torch.load(ARG[1]))); H=6; col=lambda q: H*q; pk=lambda: '%.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
plain=ns['all_terms'](); say('plain bonds',len(plain)); ch=ns['Channel'](S.AL,say)
low=ch.density(tuple(col(q)+r for q in range(1,7) for r in (H-2,H-1))); high=ch.density(tuple(col(q)+r for q in range(1,7) for r in (0,1))); say('twelve spins',low[1],high[1],pk())
def nine(edge,inner):
    key=sorted([col(q)+r for q in range(1,5) for r in edge]+[inner]); X,e=ch.density(tuple(key)); return np.tensordot(X,np.array([-.5,0,0,.5]),([key.index(inner)],[0])),e
nl={2:nine((H-2,H-1),col(2)+H-3),3:nine((H-2,H-1),col(3)+H-3)}; nu={0:nine((0,1),col(2)+2),1:nine((0,1),col(3)+2)}; say('nine spins',nl[2][1])
sys.argv=['x']; from link import rot,gate
G=gate(rot(p[1])).numpy(); Q=gate(rot(p[0])).numpy(); up=ns['U8']; m=up[:,None]==up; print('outside the sectors',abs(G[~m]).max(),abs(Q[~m]).max()); G=G*m; Q=Q*m; say('gate errors',ns['gate_error'](G),ns['gate_error'](Q))
sm=ns['Seams'](Q,G,low,high); g=.68; a=sm.small(g,nl,nu); say('inside blocks and next',a); b=sm.side(g,say); say('side',b,pk()); print('sum',a[0]+b[0],'error',a[1]+b[1])
import qgopt; from qgopt import *; torch.set_num_threads(1); D=(torch.tensor(low[0]).reshape([16]*6),torch.tensor(high[0]).reshape([16]*6),[torch.tensor(nl[j][0]).reshape(256,256) for j in (2,3)],[torch.tensor(nu[j][0]).reshape(256,256) for j in (0,1)])
if len(ARG)>2:
    env=Edge.environments(*D,p,g); E=Edge.balanced(env,1e-7,torch.float64); print('ranks',[len(q) for z in E.q for q in z]); x=energy(E,p[0],p[1],g,only='small'); y=energy(E,p[0],p[1],g); say('older code: small',float(x),'side',float(y-x),'sum',float(y))
