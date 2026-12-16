# SPDX-License-Identifier: Apache-2.0
"""Sample the pinned extended SJB49 wavefunctions, with no neural residual."""
import os,sys,time,json,hashlib
from pathlib import Path
import numpy as np
from numba import njit,prange
label=sys.argv[1]
name='square_'+label
inst=Path('instances/HEG2D_'+name+'.json')
os.environ['HEG_INSTANCE']=str(inst)
state=Path('states')/name/'final_state.npz'
from nj import logamp, kinetic_with_grad, corr_derivs,logpsi,potential,N,ND,NU,RS,L
neural=label in ['37_P_37_0_75','42_P_21_21_50']
@njit
def logvalue(x,u,c,p,w,b,a):
    if neural:return logamp(x,u,c,p,w,b,a)
    return logpsi(x,u,c,p)[1]
@njit(parallel=True)
def draw(seed,initial,u,c,p,w,b,a,n):
    C=len(initial)
    rows=np.empty((C,n,4*N+2))
    rates=np.zeros((C,2))
    for i in prange(C):
        np.random.seed(seed+i)
        x=initial[i].copy()
        val=logvalue(x,u,c,p,w,b,a)
        h=.009*(26./N)*(50/RS)**.25
        ab=0
        for t in range(2400+n*16):
            z=(x+np.random.normal(0.,h,(N,2)))%1.
            v=logvalue(z,u,c,p,w,b,a)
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
                v=logvalue(z,u,c,p,w,b,a)
                if np.log(np.random.random())<2*(v-val):
                    x=z
                    val=v
                    if t>=2400:rates[i,1]+=1
            if t>=2400 and (t-2400)%16==15:
                j=(t-2400)//16
                kin,gx=kinetic_with_grad(x,u,c,p)
                if neural:
                    gg,ll,_=corr_derivs(x,w,b,a)
                    kin-=(ll+2*np.dot(gg,gx)+np.dot(gg,gg))/(2*N*L*L)
                    gx+=gg
                V=potential(x)/(L*N)
                rows[i,j,0]=(kin+V)*1.e6
                rows[i,j,1]=V
                rows[i,j,2:2*N+2]=x.ravel()
                rows[i,j,2*N+2:]=gx
    return rows,rates/np.array([n*16.,n*4.])
if __name__=='__main__':
    start=time.time()
    with np.load(state) as f:
        assert ('w' in f)==neural
        w,b,a=[np.ascontiguousarray(f[k],dtype=float) for k in ('w','bb','a')] if neural else (np.zeros((12,1)),np.zeros(1),np.zeros(1))
        u,c,p,initial=[np.ascontiguousarray(f[k],dtype=float) for k in ('uc','ec','p','ends')]
    assert len(initial)>=32
    seed=852000+100*N+int(RS)
    rows,rates=draw(seed,np.random.default_rng(seed+77).random((32,N,2)),u,c,p,w,b,a,320)
    assert np.isfinite(rows).all()
    dst=Path('data')/('fresh'+label+'.npz')
    tmp=dst.with_suffix('.temp.npz')
    np.savez_compressed(tmp,rows=rows,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
    tmp.replace(dst)
    print(label,rates.mean(0),time.time()-start,flush=True)
