# SPDX-License-Identifier: Apache-2.0
"""Exact log-volume change and kinetic response for a frozen 12-step map."""
from flow_fit import *
results=Path('geometry')
trainids=fitseeds
archive=[643021,643022]
fresh=[643151,643152]
fitpar=np.load('combined/models.npz')['joint']
amp,p=fitpar[:12],fitpar[12:]
pairs=[i for i,k in enumerate(keys) if len(k)==2 and not k[0][0]]
active=list(idx)+pairs
modeset=select(active)
fntrace=CDLL(str((results/'trace.so').resolve())).logderiv
fntrace.argtypes=[c_int]*3+[c_void_p]*6
fntrace.restype=None
terms=np.ascontiguousarray(abc.T,dtype=np.int32)
def trace_grad(x,inv,t):
    coeff=np.repeat(t/scale/sizes,sizes)
    g=np.zeros((len(x),52))
    x=np.ascontiguousarray(x,dtype=np.float64)
    inv=np.ascontiguousarray(inv,dtype=np.float64)
    assert x.shape==(len(x),26,2) and inv.shape==(len(x),52,52)
    fntrace(len(x),len(K),len(coeff),*(r.ctypes.data for r in (K,terms,coeff,x,inv,g)))
    return g

def path(x,v,check=False):
    D=np.broadcast_to(np.eye(52),(len(x),52,52))
    Q=D
    L=np.zeros(len(x)); jgrad=np.zeros_like(v)
    for step in range(12):
        g,h,d=orbits(x,v,p/12.)
        A=h[:,0]+np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        t=trace_grad(x,inv,p/12.)
        if check:
            np.testing.assert_allclose((inv*d[:,0]).sum((1,2)),(v*t).sum(1),rtol=0,atol=1e-10)
        if step==0:
            div=12*np.trace(h[:,0],axis1=1,axis2=2)
            ddiv=trace_grad(x,D,p)
        L+=l
        jgrad+=(D.transpose(0,2,1)@t[...,None])[...,0]
        D=A@D
        Q=inv@Q
        x=x+g.reshape(x.shape)
    if check:np.testing.assert_allclose(D.transpose(0,2,1)@Q,np.broadcast_to(np.eye(52),D.shape),atol=1e-12)
    return x,L,jgrad,Q,div,ddiv

def process_slice(x,u,v,e,w,check=False):
    y,L,t,Q,div,dd=path(x,v,check)
    f,g=fields(x,v,modeset,True)
    f=np.column_stack([f,L,div])
    g=np.concatenate([g,t[...,None],dd[...,None]],axis=-1)
    r=(Q@u[...,None])[...,0]
    base=e+1e6*((((r-u)*(r+u)-v*t).sum(1))/DEN+potential(y)-w)
    R=Q@g
    lin=2e6/DEN*(np.einsum('nji,nj->ni',R,r)-np.einsum('nji,nj->ni',g,v))
    quad=1e6/DEN*(R.transpose(0,2,1)@R)
    return L,base,f,lin,quad

def src(s):
    return (results if s in fresh else Path('combined') if s in archive else folder)/f'prep{s}.npz'
def piece(args):
    s,i=args
    data=np.load(src(s))
    arr=[data[k][i:i+1200] for k in ['x','u','v','e','w']]
    return tuple(map(np.concatenate,zip(*(process_slice(*(a[j:j+60] for a in arr),check=(i+j==0)) for j in range(0,1200,60)))))
def run(seeds):
    assert all(src(s).is_file() for s in seeds)
    with ProcessPoolExecutor(7) as pool:
        rows=pool.map(piece,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            vals=dict(zip(['log','energy','basis','lin','quad'],map(np.concatenate,zip(*(next(rows) for i in range(8))))))
            assert all(np.isfinite(a).all() for a in vals.values())
            np.savez(results/f'work{s}.npz',**vals)
            print(s,vals['log'].std(),vals['energy'].mean(),flush=True)
if __name__=='__main__':
    run(dict(train=trainids,archive=archive,fresh=fresh)[sys.argv[1]])
