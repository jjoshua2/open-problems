"""densities of the program against the older code: tden.py state [big]"""
import sys,time,pickle,resource; ARG=sys.argv[1:]; sys.path.insert(0,'/home/user/kag'); import numpy as np
ns={}; exec('import numpy as np, math, time, sys, itertools\nimport mpmath as mp\nfrom functools import lru_cache\n'+open('/home/user/ss/run/trusted2.txt').read(),ns); S=pickle.load(open(ARG[0],'rb'))[0]; t0=time.time(); ch=ns['Channel'](S.AL,lambda *a: print(*a,f'{time.time()-t0:.1f}s',flush=True)); H=S.W//2
pk=lambda: '%.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
def tr(X):
    while X.ndim: X=X[0]+X[3]
    return float(X)
col=lambda q: H*q; k12=[col(q)+r for q in range(1,7) for r in (H-2,H-1)]; k9=sorted([col(q)+r for q in range(1,5) for r in (H-2,H-1)]+[col(2)+H-3]); k2=[3,5]
if len(ARG)<2:
    import cert; old=cert.Channel(S.AL,lambda *a:0)
    for k in (k2,k9,k12[1:-1]): X,e=ch.density(tuple(k)); Y,f=old.density(tuple(k)); d=(X-Y).reshape([2]*(2*len(k))); print(len(k),'spins: errors %.1e (old %.1e)'%(e,f),'difference in trace norm %.1e'%np.linalg.svd(d.transpose([2*i for i in range(len(k))]+[2*i+1 for i in range(len(k))]).reshape(2**len(k),-1),compute_uv=False).sum(),'trace',tr(X),flush=True)
t=time.time(); X,e=ch.density(tuple(k9)); print('nine: error %.1e trace %.12f'%(e,tr(X)),f'{time.time()-t:.1f}s',pk(),flush=True); t=time.time(); X,e=ch.density(tuple(k12)); print('twelve: error %.1e trace %.12f'%(e,tr(X)),f'{time.time()-t:.1f}s',pk(),flush=True)
