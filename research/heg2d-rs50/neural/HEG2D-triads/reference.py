# SPDX-License-Identifier: Apache-2.0
import numpy as np, json,sys
from spin_flow import basis,DEN,OUT,N,read,refit,FIT,NEW
from response_test import matrix,motion
from move import potential
from fit_modes import digest
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path('response-results')
fit=json.loads((ROOT/'fit.json').read_text())
P=np.array(fit["models"]["joint"]["params"])
train=sum([list(FIT[b]) for b in FIT],[])
valid=sum([list(NEW[b]) for b in NEW],[])
test=sum(fit["test"].values(),[])
def data(s):
    file=OUT/f"samples_{s}.npz"
    with np.load(file) as z:
        b=int(z['base'])
        if s in test:
            assert digest(file)==str(np.load(ROOT/f"test_{s}.npz")['sha256'])
            assert int(z['seed'])==s and s in fit['test'][str(b)]
            return z['energy'].ravel(),z['positions'].reshape(-1,N,2),z['gradient'].reshape(-1,52),np.zeros(8)
        e,x,g,d=read(b,s)
        return e.ravel(),x,g,d
def direction(y,t,g):
    v=g.reshape(y.shape)
    eps=1.e-5/np.maximum(1.,abs(v).max(axis=(1,2),keepdims=True))
    plus,minus=[np.linalg.slogdet(matrix(y+s*eps*v,t))[1] for s in (1,-1)]
    return (plus-minus)/(2*eps.ravel())
def process(y,g,d,e):
    l0,e0,g0=refit(y,g,d)
    l1,e1,h=refit(y,g0,P[:8])
    t=P[8:]
    A=matrix(y,t)
    sign,l2=np.linalg.slogdet(A)
    assert (sign==1).all()
    r=np.linalg.solve(A,h[...,None])
    grad=np.linalg.solve(A,r)[...,0]-h
    correction=((h*grad).sum(1)-direction(y,t,h))/DEN+potential(y+motion(y,t))-potential(y)
    return l0+l1+l2,1e6*(e+e0+e1+correction),grad
def run(s):
    e,y,g,d=data(s)
    w,v,z=map(np.concatenate,zip(*(process(y[i:i+100],g[i:i+100],d,e[i:i+100]) for i in range(0,len(e),100))))
    if s in test:
        a=np.load(ROOT/f"test_{s}.npz")['joint'].reshape(-1,3)
        np.testing.assert_allclose(w,a[:,0],atol=1e-10,rtol=0)
        np.testing.assert_allclose(v,1e6*(e+a[:,1]),atol=1.e-6,rtol=0)
    np.savez(f'cache/{s}.npz',log=w,energy=v,z=z)
    print(s,np.average(v,weights=np.exp(w)),v.std(),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(7) as ex:
        list(ex.map(run,{'train':train,'valid':valid,'test':test}[sys.argv[1]]))
