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
state=Path('states')/(name+('_sjb49' if label.startswith('42_') else ''))/'final_state.npz'
if label=='37_P_37_0_75':state=Path('training')/name/'sjb_state.npz'
# Expose gx already calculated by the upstream kinetic routine. No changes to its value.
src=Path('heg2d_sjb.py').read_text()
line='0.5 * np.dot(gx, gx) / (L * L * N)\n'
assert src.count(line)==1
exec(compile(src.replace(line,line.rstrip()+', gx\n'),'heg2d_sjb.py','exec'),globals())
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
        for t in range(1200+n*16):
            z=(x+np.random.normal(0.,h,(N,2)))%1.
            v=logpsi(z,u,c,p)[1]
            if np.log(np.random.random())<2*(v-val):
                x=z
                val=v
                if t>=1200:rates[i,0]+=1
                else:ab+=1
            if t<1200 and (t+1)%200==0:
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
                    if t>=1200:rates[i,1]+=1
            if t>=1200 and (t-1200)%16==15:
                j=(t-1200)//16
                kin,kg,gx=kinetic(x,u,c,p)
                V=potential(x)/(L*N)
                rows[i,j,0]=(kin+V)*1.e6
                rows[i,j,1]=V
                rows[i,j,2:2*N+2]=x.ravel()
                rows[i,j,2*N+2:]=gx
    return rows,rates/np.array([n*16.,n*4.])
if __name__=='__main__':
    start=time.time()
    with np.load(state) as f:
        assert 'w' not in f
        u,c,p,initial=[np.ascontiguousarray(f[k],dtype=float) for k in ('uc','ec','p','ends')]
    assert len(initial)>=32
    seed=651000+100*N+int(RS)
    rows,rates=draw(seed,initial[:32],u,c,p,320)
    assert np.isfinite(rows).all()
    dst=Path('data')/(label+'.npz')
    tmp=dst.with_suffix('.temp.npz')
    np.savez_compressed(tmp,rows=rows,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
    tmp.replace(dst)
    print(label,rates.mean(0),time.time()-start,flush=True)
