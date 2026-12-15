# SPDX-License-Identifier: Apache-2.0
"""Periodic Gaussian crystal Slater-Jastrow VMC with analytic kinetic energy."""
import numpy as np,json,sys,time
from pathlib import Path
from numba import njit,prange
from nodebase import N,L,potential
from lattice_order import lattices,reduce_basis
root=Path('order')
B=np.array([12.,24.,48.,96.,192.,384.])
M=len(B)+1
scale=1.e6/(2*N*L**2)
pi=np.pi
def sites(name):
    if name=="relaxed":return np.ascontiguousarray(np.load(root/"relax.npz")["x"][64]),None
    if name=='square':Q=np.array([[5,-1],[1,5]])
    else:Q=np.array([[3,-4],[5,2]])
    for h,x in lattices():
        y=x@Q.T
        if np.max(abs(y-y.round()))<1.e-9:break
    else:raise ValueError
    # color by a nontrivial parity of integer lattice coordinates
    n=y.round().astype(int)
    color=n.sum(1)%2
    assert color.sum()==13
    return np.ascontiguousarray(x[color.argsort()]),Q
@njit
def table(x):
    c=np.cos(2*pi*x);s=np.sin(2*pi*x)
    return np.column_stack((c,s))
@njit(inline='always')
def dist(a,b):
    return (2.-a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3])/(2*pi*pi)
@njit
def evaluate(x,sites,a,detail):
    c=table(x)
    gamma=np.exp(a[-1])
    F=np.zeros(M)
    grad=np.zeros((26,2))
    G=np.zeros((M,52))
    lap=0.;sl=0.
    for i in range(1,26):
        for j in range(i):
            d=dist(c[i],c[j])
            r=0.;t=0.
            for k in range(M-1):
                z=np.exp(-B[k]*d)
                F[k]+=z
                if detail:
                    r-=B[k]*z*a[k];t+=B[k]*B[k]*z*a[k]
                    for u in range(2):
                        g=-B[k]*z*(c[i,u+2]*c[j,u]-c[i,u]*c[j,u+2])/pi
                        G[k,2*i+u]+=g
                        G[k,2*j+u]-=g
            if detail:
                for u in range(2):
                    g=(c[i,u+2]*c[j,u]-c[i,u]*c[j,u+2])/pi
                    grad[i,u]+=g*r
                    grad[j,u]-=g*r
                    lap+=2*(g*g*t+2*(c[i,u]*c[j,u]+c[i,u+2]*c[j,u+2])*r)
    log=a@F
    det_grad=np.zeros((26,2))
    for off in (0,13):
        phi=np.empty((13,13))
        ds=np.empty((13,13))
        for i in range(13):
            for j in range(13):
                ds[i,j]=-gamma*dist(c[off+i],sites[off+j])
                phi[i,j]=np.exp(ds[i,j])
        sg,ld=np.linalg.slogdet(phi)
        log+=ld
        if detail:
            inv=np.linalg.inv(phi)
            dd=ds*phi
            deriv=-inv@dd@inv
            for i in range(13):
                for j in range(13):
                    z=inv[j,i]*phi[i,j]
                    F[-1]+=z*ds[i,j]
                    for u in range(2):
                        g=-gamma*(c[off+i,u+2]*sites[off+j,u]-c[off+i,u]*sites[off+j,u+2])/pi
                        l=-2*gamma*(c[off+i,u]*sites[off+j,u]+c[off+i,u+2]*sites[off+j,u+2])
                        det_grad[off+i,u]+=z*g
                        sl+=z*(l+g*g)
                        G[-1,2*(off+i)+u]+=g*(z*(1+ds[i,j])+deriv[j,i]*phi[i,j])
    e=0.
    if detail:
        e=potential(x)*1.e6/(26*L)-scale*(sl+lap+((grad+2*det_grad)*grad).sum())
    return log,e,F,G
@njit(parallel=True)
def sample(init,sites,a,seeds,n,burn,skip):
    out=np.empty((len(init),n,53+M))
    jac=np.zeros((len(init),M,M))
    rates=np.zeros(len(init))
    for k in prange(len(init)):
        np.random.seed(seeds[k])
        x=init[k].copy()
        l=evaluate(x,sites,a,False)[0]
        for t in range(burn+n*skip):
            y=(x+np.random.normal(0.,.007,(26,2)))%1
            z=evaluate(y,sites,a,False)[0]
            if np.log(np.random.random())<2*(z-l):
                x=y;l=z
                rates[k]+=1
            if t>=burn and (t-burn)%skip==skip-1:
                j=(t-burn)//skip
                ll,e,F,G=evaluate(x,sites,a,True)
                out[k,j,0]=e
                out[k,j,1:1+M]=F
                out[k,j,1+M:]=x.ravel()
                jac[k]+=G@G.T
    return out,jac.sum(0)/(len(init)*n),rates/(burn+n*skip)
def fit(name,seed):
    x,Q=sites(name)
    rng=np.random.default_rng(seed)
    a=np.r_[-1.1,-.8,-1.0,-1.2,-1.5,-1.5,np.log(90.)]
    init=(x+rng.normal(0,.025,(20,N,2)))%1.
    history=[]
    for i in range(16):
        r,H,accept=sample(init,table(x),a,rng.integers(1,2**31-1,len(init)),120,500 if i==0 else 80,6)
        init=r[:,-1,1+M:].reshape(-1,N,2).copy()
        E=r[:,:,0].ravel()
        F=r[:,:,1:1+M].reshape(-1,M)
        F-=F.mean(0)
        force=2*F.T@(E-E.mean())/len(E)
        h=2*scale*H
        v=np.linalg.solve(h+.015*np.diag(h.diagonal())+.002*np.eye(M),-force)
        v*=min(.6,.3/max(np.std(F@v),1e-6),.25/max(abs(v[-1]),1e-6))
        print(name,i,round(E.mean(),2),round(E.std(),2),round(accept.mean(),3),np.round(a,3),flush=True)
        history.append(dict(a=a.tolist(),mean=E.mean(),sd=E.std(),accept=accept.mean()))
        a+=v
        a[-1]=np.clip(a[-1],np.log(8.),np.log(400.))
    best=np.mean([z['a'] for z in history[-6:]],0)
    (root/f'{name}.json').write_text(json.dumps(dict(history=history,a=best.tolist(),seed=seed),indent=2))
def test(name,seed,n=400):
    x,Q=sites(name)
    rng=np.random.default_rng(seed)
    a=np.array(json.loads((root/f'{name}.json').read_text())['a'])
    init=(x+rng.normal(0,.032,(24,N,2)))%1.
    r,_,accept=sample(init,table(x),a,rng.integers(1,2**31-1,len(init)),n,1400,12)
    print(name,seed,r[:,:,0].mean(),r[:,:,0].mean(1).std(ddof=1)/np.sqrt(24),accept.mean(),flush=True)
    np.savez_compressed(root/f'xtal{seed}.npz',x=r[:,:,1+M:].reshape(24,n,26,2),e=r[:,:,0],rates=accept)
if __name__=='__main__':
    for name,seed in [('oblique',644713),('square',644714)]:
        fit(name,seed)
        test(name,seed+100)
