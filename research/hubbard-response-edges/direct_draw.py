"""Sample the signed translation sum itself with a reversible mixture proposal."""
import numpy as np
from sampler import State,load,lib,ptr
from pathlib import Path
import ctypes as ct
import sys,time

def weights(ly):
    if ly==32:return np.array([1.,np.sqrt(2.),1.])
    if ly==16:return np.ones(8)
    raise ValueError(ly)

def mix(o,w):
    # Component log |amplitude| and fermion-corrected sign, last axis 2.
    v=np.exp(o[...,0]-o[...,0].max(-1,keepdims=True))*o[...,1]
    m=v**2*w
    total=m.sum(-1)
    return m/total[...,None],(v@w)**2/(total*w.sum())

def rotate(x,j):
    # Apply a different cyclic shift on each chain.
    ly=x.shape[-1]//6
    i=(np.arange(ly)[None,:]-j[:,None])%ly
    return np.take_along_axis(x.reshape(-1,6,ly),i[:,None,:],2).reshape(x.shape)

def get_o(st,x,w):
    return np.stack([st.shift(x,j,False)[...,:2] for j in range(len(w))],-2)

def propagate(st,x,rng,steps):
    z=np.array(x,dtype=np.int8,order='C',copy=True)
    info=np.zeros(2)
    log=np.empty(len(z))
    lib.frun(*st.args,len(z),ptr(z),ptr(rng),0,1,steps,ct.c_double(.30),80,
             None,None,ptr(log),ptr(info))
    if not np.isfinite(info).all() or not np.isfinite(log).all():raise ArithmeticError(info)
    return z,log,info

def run(ly):
    if not __debug__:raise RuntimeError('Assertions required')
    start=time.perf_counter()
    seed,n,ns=(42113,64,256) if ly==32 else (42117,32,128)
    w=weights(ly)
    name=f'direct{ly}'
    if Path(name+'_draws.npz').exists():raise FileExistsError(name)
    st=State(load(ly));gen=np.random.default_rng(seed)
    x=np.zeros((n,6*ly),np.int8)
    for row in x:
        for spin in (1,2):
            row[gen.choice(st.L,st.N//2,replace=False)] +=spin
    rng=gen.bit_generator.random_raw((n,4))
    z,logs,info=propagate(st,x,rng,256)
    j=gen.choice(len(w),n,p=w/w.sum())
    x=rotate(z,-j)
    o=get_o(st,x,w)
    rows=np.arange(n)
    error=abs(logs-o[rows,j,0]).max()
    assert error<1.e-6 and np.all(rotate(x,j)==z)
    print('single warmup',ly,n,info,'log discrepancy',error,'wall',time.perf_counter()-start,flush=True)
    X=[];O=[];acc=[];diag=[];phases=[]
    for step in range(128+ns):
        p,rx=mix(o,w)
        assert np.all((rx>0)&(rx<1+1.e-12))
        u=gen.random(n)
        j=(p.cumsum(-1)<u[:,None]).sum(-1)
        z,logs,inf=propagate(st,rotate(x,j),rng,2)
        y=rotate(z,-j);b=get_o(st,y,w)
        drift=abs(logs-b[rows,j,0]).max()
        if drift>1.e-6:raise ArithmeticError((step,drift))
        _,ry=mix(b,w)
        assert np.all((ry>=0)&(ry<1+1.e-12))
        choose=gen.random(n)*rx<ry
        o[choose]=b[choose];x[choose]=y[choose]
        acc.append(choose);diag.append([*inf,drift]);phases.append(j)
        if step>=128:
            X.append(x.copy());O.append(o.copy())
        if (step+1)%32==0:
            print('block',step+1,'accepted',round(np.mean(acc[-32:]),5),'peak sampled drift',np.max(diag,axis=0)[-1],
                  'elapsed',round(time.perf_counter()-start,1),flush=True)
    np.savez_compressed(name+'_draws',X=np.array(X),o=np.array(O),seed=seed,w=w,
                        accept=np.array(acc),phase=np.array(phases,dtype=np.int8),
                        diag=np.array(diag),warmup=info,initial_err=error)
    print('saved',ly,len(X)*n,flush=True)

if __name__=='__main__':run(int(sys.argv[1]))
