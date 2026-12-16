# SPDX-License-Identifier: Apache-2.0
"""Sample the pinned extended SJB49 wavefunctions, with no neural residual."""
from cases import key_for, seed_offset
import os,sys,time,json,hashlib
from pathlib import Path
import numpy as np
from numba import njit,prange
label=sys.argv[1]
inst=Path('instances')/(key_for(label)+'.json')
os.environ['HEG_INSTANCE']=str(inst)
state=Path('models')/label/'params.npz'
while not state.exists():time.sleep(2)
time.sleep(.5)
from nj import kinetic_with_grad,logpsi,potential,N,ND,NU,RS,L
from heg2d_sjb import from_patunz
@njit(parallel=True)
def draw(seed,initial,u,c,p,n):
    C=len(initial)
    rows=np.empty((C,n,4*N+2))
    rates=np.zeros((C,2))
    for i in prange(C):
        np.random.seed(seed+i)
        x=initial[i].copy()
        val=logpsi(x,u,c,p)[1]
        h=.009*(26./N)*(50/RS)**.25
        ab=0
        for t in range(2400+n*32):
            z=(x+np.random.normal(0.,h,(N,2)))%1.
            v=logpsi(z,u,c,p)[1]
            if np.log(np.random.random())<2*(v-val):
                x=z
                val=v
                if t>=2400:rates[i,0]+=1
                else:ab+=1
            if t<2400 and (t+1)%200==0:
                h*=np.exp(.45*(ab/200-.42))
                ab=0
            if ND and t%4==3:
                a0=np.random.randint(NU)
                b0=NU+np.random.randint(ND)
                z=x.copy()
                z[a0]=x[b0]
                z[b0]=x[a0]
                v=logpsi(z,u,c,p)[1]
                if np.log(np.random.random())<2*(v-val):
                    x=z
                    val=v
                    if t>=2400:rates[i,1]+=1
            if t>=2400 and (t-2400)%32==31:
                j=(t-2400)//32
                kin,gx=kinetic_with_grad(x,u,c,p)
                V=potential(x)/(L*N)
                rows[i,j,0]=(kin+V)*1.e6
                rows[i,j,1]=V
                rows[i,j,2:2*N+2]=x.ravel()
                rows[i,j,2*N+2:]=gx
    return rows,rates/np.array([n*32.,n*8.])
if __name__=='__main__':
    start=time.time()
    u,c,p=from_patunz(np.load(state))
    seed=860000+100*N+int(RS)+seed_offset(label)
    rows,rates=draw(seed,np.random.default_rng(seed+77).random((32,N,2)),u,c,p,160)
    assert np.isfinite(rows).all()
    dst=Path('metrics')/('draw_'+label+'.npz')
    tmp=dst.with_suffix('.temp.npz')
    np.savez(tmp,rows=rows,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
    tmp.replace(dst)
    print(label,rows[:,:,0].mean(),rows[:,:,0].mean(1).std()/np.sqrt(31),rates.mean(0),time.time()-start,flush=True)
