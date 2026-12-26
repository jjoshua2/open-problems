"""Compute small Ritz matrices from complete signed actions, no local-energy approximation."""
import numpy as np
from pathlib import Path
import time,sys
from direct_stats import REF
from analyze import paired,save
from joint import contrast
from pack_inverse import BETA,GAMMA
from pole import compute,fit,vector,diff,dataset


def values(z):
    b,a=z[...,0],z[...,1]
    t=2*(a-b)
    d=a*a+t*t
    q=np.divide(a*t,d,out=np.zeros_like(d),where=d>0)
    u=2*q;v=np.divide(a*a-t*t,d,out=np.zeros_like(d),where=d>0)
    # Old features, bare displacement and next two angular harmonics.
    return np.stack([a,a*q,t*q,t,a*u*v,a*u*u,a*u*v*v,a*u*u*v],-1)

def read(ly,partial=False):
    from neighbor import sample
    tag='direct' if ly==16 else 'thin'
    d=sample(ly,tag)
    block=[]
    p=Path(f'neighbor_{ly}_{tag}_all')
    for i in range(0,d['X'].size//(6*ly),128):
        f=p/f'{i}.npz'
        if partial and not f.exists():break
        with np.load(f) as a:
            X=a['X'];z=a['z']
            assert np.array_equal(X,d['X'].reshape(-1,6*ly)[i:i+len(X)])
        v=values(z)
        f=v[:,0,:]
        h=8*(X==3).mean(1,keepdims=True)*f-v[:,1:,:].sum(1)/(6*ly)
        block.append(np.stack([f,h],axis=1))
    return np.concatenate(block,axis=0).reshape(-1,d['X'].shape[1],2,8)

def matrix(d):
    b=d[...,0,:];h=d[...,1,:]
    n=b[...,None]*b[...,None,:]
    l=b[...,None]*h[...,None,:]
    H=.5*(l+l.swapaxes(-1,-2))
    # Exact Hermiticity control variate. For cross terms put H on
    # the sampled parent, which has much smaller sampling noise.
    H[...,0,:]=H[..., :,0]=b*h[...,0,None]
    return np.stack([H,n],-3)

def analyze_actions(ly,d):
    b,h=d[...,0,:],d[...,1,:]
    E=h[...,0]
    z=b[...,3]/2
    # Bare residual (H-Eref) B/A, in total rather than per-site units.
    k=(E-.5*h[...,3]-REF[ly]*(1.-z))*(ly*6)
    print('n',ly,len(z)*z.shape[1],'E',E.mean())
    for lim in [1.,2.,5.,10.]:
        g=np.stack([np.tanh(k/lim),b[...,1],b[...,2]],-1)
        a=g.reshape(-1,g.shape[-1]);e=E.ravel()
        c=np.linalg.lstsq(a-a.mean(0),e-e.mean(),rcond=None)[0]
        print(lim,'R2',1-(E-g@c).var()/E.var(),'scale',c*ly*6)
    Z=matrix(d)
    A,N=fit(Z)
    print('action g',A[0].round(6),'eig',np.linalg.eigvalsh(A[1:,1:]).round(5))
    for j in [2,3,5,7]:
        m=A[1:j+1,1:j+1]
        y=np.linalg.solve(m+.0008*np.eye(j),-A[0,1:j+1])
        c=np.pad(y,(0,7-j))
        print('mixed',j,'coeff',c.round(5),'gain and SE',np.round(np.array(diff(Z,c))*[-1e6,1e6,-1e6],2))
    for c in [[BETA,GAMMA],[.035,.010]]:
        print('frozen',c,'gain/se',np.round(np.array(diff(Z,c+[0]*5))*[-1e6,1e6,-1e6],2))
if __name__=='__main__':
    for n in (16,32):
        a=read(n,'--partial' in sys.argv)
        analyze_actions(n,a)
