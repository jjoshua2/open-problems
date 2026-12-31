from pathlib import Path
from fractions import Fraction as F
import os,time,json,hashlib
import numpy as np
from scipy.linalg import eigh
T=2**20;Q=2**40;deadline=float(os.environ['DEADLINE_MONOTONIC'])
sm=np.loadtxt('spectator-map.tsv',dtype=np.int64);reps=sorted(set(sm[:,2]));assert len(reps)==73
ad=np.loadtxt('adj.tsv',dtype=np.int64);base=np.zeros((1001,1001));base[ad[:,0],ad[:,1]]=ad[:,2];assert np.array_equal(base,base.T)
rows=[l.split() for l in open('base-diags.tsv')][:73073]
mid=np.asarray([float(F(int(N),int(D))) for s,b,a,N,D in rows],dtype='<f8').reshape(73,1001);mid.tofile('midpoints.f64le')
receipts=[]
for k,b in enumerate(reps):
 A=base.copy();A[np.diag_indices(1001)]=mid[k]
 st=time.monotonic();e,v=eigh(A,driver='evr',subset_by_index=[0,1],check_finite=True);dt=time.monotonic()-st
 assert e.shape==(2,) and v.shape==(1001,2) and np.isfinite(e).all() and np.isfinite(v).all() and e[0]<=e[1]
 u=v[:,0];norm=float(np.linalg.norm(u));assert abs(norm-1)<=1e-10
 q=np.copysign(np.floor(np.abs(u/norm*Q)+.5),u).astype('<i8');assert np.any(q) and np.max(np.abs(q))<=Q
 with open('raw-vectors.f64le','ab') as f:np.asarray(u,dtype='<f8').tofile(f)
 with open('u-vectors.i64','ab') as f:q.tofile(f)
 f=F(float(e[1]));margin=max(F(1,4096),abs(f)/100);p=((f-margin)*T).__floor__();et=(F(float(e[0]))*Q).__floor__()
 receipts.append(dict(rep=b,theta0=float(e[0]).hex(),theta1=float(e[1]).hex(),norm=norm.hex(),p=p,e_tick=et,seconds=dt,matrix_sha=hashlib.sha256(A.tobytes()).hexdigest()))
 Path('proposals.json').write_text(json.dumps(receipts,indent=2)+'\n')
 with open('target-p.tsv','a') as o:o.write(f'0\t{b}\t{p}\n')
 assert p>0 and F(et,Q)<F(p,T)
 if k==0:
  forecast=2*dt*73+240;print('first solve',dt,forecast,'remaining',deadline-time.monotonic(),flush=True);assert forecast<deadline-time.monotonic()
 assert time.monotonic()<deadline
assert len(receipts)==73
