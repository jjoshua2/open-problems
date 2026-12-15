# SPDX-License-Identifier: Apache-2.0
"""Exact amplitude response along a composed periodic Gaussian flow."""
import json,sys
from ctypes import c_double
from scipy.optimize import minimize
from scipy.special import softmax
from multi import *
from grid import energy
from tune_replay import vary
from replay_triads import pair
out=Path('evolve')
alpha=json.loads((root/'tune.json').read_text())['scale']
direct=[644011,644012,644131,644132,644251,644252]
scaled=CDLL(str((out/'scaled.so').resolve())).scaled
scaled.argtypes=[c_double,c_int]+[c_void_p]*6
scaled.restype=None

def kernel(x,v,b):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2) and v.shape==(n,52) and b>=.6
    U=np.empty(n);g=np.zeros((n,52));h=np.zeros((n,52,52));d=np.zeros_like(h)
    scaled(b,n,*(a.ctypes.data for a in (x,v,U,g,h,d)))
    return U,g,h,d

def integrate(row,widths,steps,along=False,force=False):
    x,u,v,e,w,log=row
    n,k=len(x),len(widths)
    F=np.zeros((n,k*(1+along)+int(force)))
    lin=np.zeros_like(F)
    r=np.zeros((n,52,F.shape[1]+1))
    r[:,:,0]=u
    delta=-(u*u).sum(1)
    for j,p in enumerate(steps):
        assert len(p)==k and sum(map(abs,p))<1.85
        move=np.zeros_like(u)
        A=np.zeros((n,52,52));D=np.zeros_like(A)
        for i,(b,c) in enumerate(zip(widths,p)):
            if not c and j and not along:continue
            U,g,h,d=kernel(x,v,b)
            if not j or along:
                B=-384*np.pi**2*b*g
                q=i+(k if j else 0)
                fac=1/(len(steps)-1) if j else 1.
                F[:,q]-=4*fac*U
                r[:,:,q+1]+=fac*B
                lin[:,q]-=fac*(v*B).sum(1)
            if force and j==0:
                assert k==1 and b==2 and len(steps)==8
                unit=6*192*np.pi**2*b
                F[:,-1]=-4*unit*(g*g).sum(1)
                grad=-4*unit*(h@g[:,:,None])[:,:,0]
                r[:,:,-1]=grad
                lin[:,-1]=-(v*grad).sum(1)
            if c:
                move+=c*g
                A+=c*h
                D+=c*d
        x=x+move.reshape(x.shape)
        A+=np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log=log+l
        delta-=(inv*D).sum((1,2))
    M=(r.transpose(0,2,1)@r)
    E=e+1e6*((delta+M[:,0,0])/DEN+energy(x)-w)
    return log,F,E,2e6/DEN*(lin+M[:,0,1:]),1e6/DEN*M[:,1:,1:]

def objective(a,z,grad=True):
    l,F,e,h,Q=z
    t=Q@a
    y=e+(h+t)@a
    p=softmax(l+F@a)
    E=p@y
    if not grad:return np.c_[l+F@a,y]
    return E,p@(h+2*t)+(p*(y-E))@F

def fit(zs,reg=.01):
    def fn(a):
        f,g=zip(*(objective(a,z) for z in zs))
        return np.mean(f)+reg*(a@a),np.mean(g,0)+2*reg*a
    a=minimize(fn,np.zeros(zs[0][1].shape[1]),jac=True,method='BFGS',tol=1.e-6)
    assert np.linalg.norm(a.jac)<.002,(a.message,a.jac)
    return a.x

def loadrow(s):
    if s in direct:
        z=np.load(out/f'base{s}.npz')
        return tuple(z[k] for k in ['x','u','v','e','w','log'])
    return data(s)

def job(t):
    s,i,step,spec=t
    row=block(loadrow(s),slice(i,i+1200,step))
    return parts(row,lambda r:integrate(r,*spec),100)
def batches(pool,seeds,spec,step=1):
    jobs=pool.map(job,[(s,i,step,spec) for s in seeds for i in range(0,9600,1200)])
    for s in seeds:
        yield tuple(map(np.concatenate,zip(*(next(jobs) for i in range(8)))))
def tuned(s):
    return vary(dict(np.load(root/f'{"trainGauss" if s in trainids else "gauss"}{s}.npz')),alpha)
def tune(pool,spec,step=1,reg=.01):
    zs=list(batches(pool,trainids,spec,step))
    a=fit(zs,reg)
    gains=[]
    for j,(s,z) in enumerate(zip(trainids,zs)):
        cv=fit(zs[:j]+zs[j+1:],reg)
        y=tuned(s).reshape(-1,2)[::step]
        gains.append(objective(cv,z)[0]-softmax(y[:,0])@y[:,1])
    eff=[1/(len(z[0])*np.sum(softmax(z[0]+z[1]@a)**2)) for z in zs]
    print(spec[0],spec[1][0],len(spec[1]),spec[2],np.round(a,4),round(np.mean(gains),4),np.round(gains,3),round(min(eff),3),flush=True)
    return a,gains
def plan(bs,ts,n=3,along=False):
    return (bs,[[t/n for t in ts]]*n,along)
if __name__=='__main__':
    with ProcessPoolExecutor(7) as pool:
        for n in [3,2,6,12]:
            tune(pool,plan([1],[3],n),10)
        for b in [.6,.8,1,1.2,1.6,2,3]:
            for t in [2,3,4.5]:
                tune(pool,plan([b],[t],3,True),10)
