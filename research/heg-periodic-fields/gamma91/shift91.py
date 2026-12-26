"""Signed identity for uniform subgroups of primitive translations or the Haar limit."""
import argparse
import time
import resource
import numpy as np
from crystal91 import Crystal91
from sample91 import dump,sha
from plane import data
from bridge import log_gaussian,shifts,MASS
from stats31 import ratio_rows,summarize


def project(s,x,pot,seed,grid):
    n=len(x)
    if grid:
        a=np.arange(grid)/grid
        h=np.array(np.meshgrid(a,a)).reshape(2,-1).T
        h=(h-np.rint(h))@s.cell
        g=np.exp(log_gaussian(s,h))
        g/=g.mean()
        rng=np.random.Generator(np.random.Philox(seed))
        anchor=rng.choice([0,-1,1],size=n,p=[MASS,(1-MASS)/2,(1-MASS)/2])
        idx=rng.choice(len(h),n,p=g/g.sum())
        k=anchor!=0
        idx[k]=rng.integers(len(h),size=k.sum())
        h,lg=h[idx],np.log(g[idx])
    else:
        anchor,h=shifts(s,n,seed)
        lg=log_gaussian(s,h)
    z=np.empty((n,5))
    for i in range(0,n,256):
        a=slice(i,i+256)
        center=x[a]-anchor[a,None,None]*h[a,None,:]*.5
        l=s.ev(center-h[a,None,:]*.5,1)
        r=s.ev(center+h[a,None,:]*.5,1)
        m=s.ev(center)
        assert np.all(abs(l[:,1]*r[:,1])==1)
        den=np.logaddexp(np.log(MASS)+lg[a]+2*m[:,0],
              np.log((1-MASS)/2)+np.logaddexp(2*l[:,0],2*r[:,0]))
        w=l[:,1]*r[:,1]*np.exp(l[:,0]+r[:,0]-den)
        t=(s.kinetic(l)+s.kinetic(r))/2
        b=t-s.K*(l[:,5:]*r[:,5:]).sum(1)
        def total(v):
            return v[:,5:].reshape(-1,s.n,2).sum(1)
        cm=s.K/s.n*(total(l)*total(r)).sum(1)
        z[a]=np.c_[w,t+pot[a],t,b,cm]
    assert np.isfinite(z).all() and abs(z[:,0]).max()<=1/(1-MASS)+1e-9
    return z


def check(k,j):
    tick=time.monotonic()
    d=data(k)
    assert d['valid'] and sha(d['fit'])==d['modelSHA256']
    s=Crystal91(d['fit'])
    with np.load('work/day/'+k+'.npz') as a:
        x,y=a['x'],a['rows']
    seed=d['seed']+200000+j*10000
    z=project(s,x.reshape(-1,91,2),(y[:,:,1]-y[:,:,2]).ravel(),seed,j).reshape(*x.shape[:2],5)
    w,e,t,b,c=z.transpose(2,0,1)
    items={k:ratio_rows(v,w) for k,v in dict(E=e,T=t,V=e-t,B=b,CM=c,Bragg=y[:,:,7]).items()}
    items['pin']=ratio_rows(y[:,:,1],y[:,:,0])
    forms={k:{k:1} for k in items}
    forms.update(gain={'pin':1,'E':-1})
    a=summarize(items,forms)
    a.update(key=k,seed=seed,grid=j,model=d['fit'],seconds=time.monotonic()-tick,
             peakKiB=resource.getrusage(0).ru_maxrss)
    if j==1:
        np.testing.assert_allclose(w,1.,rtol=0,atol=1e-10)
        np.testing.assert_allclose(e,y[:,:,1],rtol=0,atol=1e-6)
    dump(f'shift{k}g{j}',a)
    print(k,j,*[np.round(a['stats'][i]['value'],5) for i in ('E','gain','B','CM')],
          round(a['weights']['E']['ESS'],3),round(a['seconds'],1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('key')
    p.add_argument('grid',nargs='+',type=int,help='0 Haar, 1 pinned, k for k x k')
    args=p.parse_args()
    for j in args.grid:
        check(args.key,j)
