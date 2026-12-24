# Parity: C kernel vs direct NumPy transcription of state_entry.py equations
# (capped three-electron term included). No cloned code executed.
import numpy as np, subprocess, os, json
from common import *
rng=np.random.default_rng(20261224)
X=rng.random((128,42))*L
write_X('testX.bin',X[None])
env=dict(os.environ,OMP_NUM_THREADS='2')
subprocess.run(['./kernel','eval','params-final.txt','testX.bin','testEval.bin'],check=True,env=env)
ev=read_eval('testEval.bin')
z=np.load('params-final.npz'); Lc=L/2; cap=float(z['tcap'])
m=np.array([(a,b) for a in range(-9,10) for b in range(-9,10)]); e=(m**2).sum(1)
m=m[np.lexsort((m[:,1],m[:,0],e))]; occ=m[:21]
half=np.array([v for v in occ if v[0]>0 or (v[0]==0 and v[1]>0)],float)*(2*np.pi/L)
print('nk half',len(half),'max e',(occ**2).sum(1).max(),'cap',cap)
def poly(r,c): return np.where(r<Lc,(r-Lc)**3*np.polyval(c[::-1],r),0.0)
cu=np.concatenate([z['u_par'][:1],[(3*Lc**2*z['u_par'][0]-1/3)/Lc**3],z['u_par'][1:]])
shells=[1,2,4,5]; mm=np.array([(a,b) for a in range(-3,4) for b in range(-3,4)])
Gs=[mm[(mm**2).sum(1)==s]*(2*np.pi/L) for s in shells]
MS=(1,2,3,4,6); WS=(1.2,2.0,3.0); c3=z['c3'].reshape(3,5)
las=[];sgs=[]
for x in X:
    r=x.reshape(21,2); d=r[:,None,:]-r[None,:,:]; d-=L*np.round(d/L)
    r2=(d**2).sum(-1); dist=np.sqrt(np.where(~np.eye(21,dtype=bool),r2,1.0))
    iu=np.triu_indices(21,1)
    J=poly(dist,cu)[iu].sum()
    for s,g in enumerate(Gs): J+=z['p'][s]*np.cos(d[iu]@g.T).sum()
    eta=np.where(~np.eye(21,dtype=bool),poly(dist,z['eta_par']),0.0)
    y=r+(eta[...,None]*d).sum(1)
    cut=np.where((~np.eye(21,dtype=bool))&(r2<Lc**2),(1-r2/Lc**2)**3,0.0)
    zz=d[...,0]+1j*d[...,1]; wi=np.zeros(21)
    for wi_,wrs in enumerate(WS):
        w=wrs*RS; g=np.exp(-r2/(2*w*w))*cut; zw=zz/w; pw=np.ones_like(zw); powers={}
        for mm_ in range(1,7): pw=pw*zw; powers[mm_]=pw
        for mi,m_ in enumerate(MS):
            t=g*powers[m_]; Zi=t.sum(1)
            wi-=c3[wi_,mi]*(np.abs(Zi)**2-np.sum(np.abs(t)**2,1))/21
    J+=np.sum(cap*np.tanh(wi/cap))
    ph=y@half.T; A=np.concatenate([np.ones((21,1)),np.cos(ph),np.sin(ph)],1)
    s,l=np.linalg.slogdet(A); las.append(J+l); sgs.append(s)
las=np.array(las);sgs=np.array(sgs)
print('max|dlogabs| C vs numpy state equations',np.max(np.abs(ev[:,1]-las)))
print('sign match',bool(np.all(ev[:,2]==sgs)))
json.dump({'max_dlogabs':float(np.max(np.abs(ev[:,1]-las))),'sign_match':bool(np.all(ev[:,2]==sgs))},open('parity.json','w'))
