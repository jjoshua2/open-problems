# SPDX-License-Identifier: Apache-2.0
"""Fresh high-density checks using the earlier plain SJB sampler."""
import time,sys,hashlib
from pathlib import Path
import numpy as np
from sample import draw,N,RS,state,from_patunz
from generate import chunk
from equations import unpack
t=time.process_time()
label=sys.argv[1]
assert RS==5 and N in [21,26]
seed=882210+N*100
L=RS*np.sqrt(N*np.pi)
raw,rates=draw(seed,np.random.default_rng(seed+77).random((32,N,2)),*from_patunz(np.load(state)),80)
a=raw.reshape(-1,4*N+2)
x=a[:,2:2+2*N].copy().reshape(-1,N,2)
u=a[:,2+2*N:].copy()
z=np.vstack([chunk(N,RS,L,1.,x[i:i+32],u[i:i+32],u[i:i+32],a[i:i+32,0],np.zeros(32),i==0)
             for i in range(0,len(x),32)]).reshape(32,80,2,54)
if "--half" in sys.argv:
    old=np.load("archive/"+label+".npz")
    np.testing.assert_allclose(old["e"],raw[:,:,0],rtol=0,atol=1.e-7)
    np.testing.assert_allclose(old["z"][:,:,:2],z[:,:,1,:2],rtol=0,atol=1.e-7)
    np.savez_compressed("archive/"+label+"_half.npz",z=z[:,:,0])
    print("half",label,time.process_time()-t,flush=True)
    sys.exit(0)
l,e,F,M,K=unpack(z[:,:,1])
idx=[0,1,6,7]
A=K[:,:,idx,:][:,:,:,idx]
series=np.concatenate([l[...,None],e[...,None],F[:,:,idx],M[:,:,idx],A[:,:,*np.triu_indices(4)]],axis=2)
assert np.isfinite(series).all()
Path('archive').mkdir(exist_ok=True)
np.savez_compressed('archive/'+label+'.npz',z=series,e=raw[:,:,0],point=raw[:4,0,:],seed=seed,rates=rates,
                    sha=hashlib.sha256(Path(state).read_bytes()).hexdigest())
print(label,time.process_time()-t,flush=True)
