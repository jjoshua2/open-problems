# SPDX-License-Identifier: Apache-2.0
"""Freeze the 2-scale map. Retain all vectors for subsequent changes of coordinates."""
from evolve import *
here=Path('coupled')
train=direct[2:]
check=direct[:2]
fresh=[644371,644372,644491,644492]
confirm=[644611,644612]
coef=np.array(json.loads((out/'split.json').read_text())['a'])
def push(row):
    x,u,v,e,w,log=row
    r=u.copy()
    change=-(u*u).sum(1)
    for j in range(8):
        a,c=coef[:2] if j==0 else coef[2:]/7
        U,f,_,_=kernel(x,v,1.)
        V,g,h,d=kernel(x,v,2.)
        b=-384*np.pi**2*(a*f+2*c*g)
        A=np.eye(52)+1.5*h
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        change-=2*(v*b).sum(1)+1.5*(inv*d).sum((1,2))
        r=(inv@(r+b)[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        log=log+l-4*(a*U+c*V)
        x=x+1.5*g.reshape(x.shape)
    W=energy(x)
    E=e+1e6*((change+(r*r).sum(1))/DEN+W-w)
    return x,r,v,E,W,log
def source(s):return here if s in fresh+confirm else out
def get(s,raw=False):
    path=source(s)/f'base{s}.npz' if raw else here/f'state{s}.npz'
    with np.load(path) as d:return tuple(d[k] for k in ('x','u','v','e','w','log'))
def part(t):
    s,i=t
    return parts(block(get(s,True),slice(i,i+1200)),push,100)
def run(seeds):
    with ProcessPoolExecutor(6) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            row=tuple(map(np.concatenate,zip(*(next(jobs) for _ in range(8)))))
            row[5][:]-=np.load(source(s)/f'{s}.npz')['extra'].ravel()
            old=np.c_[row[5],row[3]].reshape(24,400,2)
            if s in fresh:
                print('log density mismatch',np.max(abs(row[5])),flush=True)
                np.testing.assert_allclose(row[5],0,rtol=0,atol=1.e-9)
            elif s not in confirm:np.testing.assert_allclose(old,np.load(out/f'split_{s}.npz')['split'],rtol=0,atol=1.e-8)
            np.savez(here/f'state{s}.npz',**dict(zip(['x','u','v','e','w','log'],row)))
            print(s,row[3].mean(),row[3].std(),flush=True)
if __name__=='__main__':run(list(map(int,sys.argv[1:])) if len(sys.argv)>1 else train+check)
