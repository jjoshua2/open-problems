import os,sys
from pathlib import Path
import numpy as np
os.environ['LOCAL_MATS']='localF_mats.npz';os.environ['LOCAL_BASIS']='localF_basis.npz';os.environ['GRAPH']='graph33.json'
sys.path.insert(0,str(Path.cwd()))
from local import *
import mps_screen as ms
q=np.load('seed_q.npy')
raws=raw(q,getkeys('F')).astype(float);norms=np.load('localF_mats.npz')['norms']
# norm from local.py was q normalized by ||q||; regenerate normalized raw then same transform
raws/=np.linalg.norm(q.astype(float));B=(raws/norms)@ms.L
assert np.max(abs(B.T@B-np.eye(B.shape[1])))<1e-7
def Hs(V):
 z=np.zeros_like(V)
 for i,j,w in edges:
  if w!=4:continue
  z+=(2*digits[:,i]-1)[:,None]*(2*digits[:,j]-1)[:,None]*V+2*(digits[:,i]!=digits[:,j])[:,None]*V[words^pw[i]^pw[j]]
 return z
hs=B.T@Hs(B)/4;hd=ms.h-.8*hs
# Side-only MPO (raw p operators projected; factor /4)
orig=ms.graph['links'];original_h=ms.h
def make(g):
 ms.h=hd+g*hs;ms.graph['links']=[(a,b,i,j,(5*g if w==4 else 5))for a,b,i,j,w in orig]
 return ms.mpo(3,3)[1]
old=np.load('ssF333x3_chi40_s0.npz');A=[old[f'A{k}']for k in range(9)]
target=.675
ms.h=hd+target*hs
ms.graph['links']=[(a,b,i,j,(5*target if w==4 else 5))for a,b,i,j,w in orig]
os.environ['MPS_WARM']='ssF333x3_chi40_s0.npz'
# Numerical screen only; no write. End energy from optimized sweep.
def receipt(path,**kw):
 print('SCREEN RESULT target',target,'energy',float(kw['energy']),'dimer threshold',-.375,flush=True)
 # evaluate g=.679 for same state and side slope via full contracted MPS.
 A=[kw[f'A{k}']for k in range(9)]
 def E(g):
  W=make(g);e=np.ones((1,1,1))
  for a,w in zip(A,W):e=ms.left_env(e,a,w)
  return float(e[0,0,0]/144)
 e0,e1=E(0),E(1)
 print('TARGET NUMERIC affine',e0,e1-e0,'crossing',(-.375-e0)/(e1-e0),'energy .679',E(.679),flush=True)
np.savez_compressed=receipt
ms.main(3,3,1,16,8,4)
