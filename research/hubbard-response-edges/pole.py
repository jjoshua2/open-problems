"""Signed homogeneous reweighting. Estimate the quadratic term on a single edge per block."""
from pathlib import Path
import csv
import numpy as np
from analyze import vectors,save,paired
from direct_stats import parts,ingredients,REF
from bridge_stats import read,weights,window,STRIPES
from joint import kernel,contrast
from motif import child

def coeff(z):
    # r below is (response-bare)/response.
    t=2*z
    a=t/(1+t*t);b=t*a
    return np.stack([a,b,t],-1)

def chart(o,v,ly,orbit):
    a,_=vectors(o)
    if orbit:
        k=STRIPES['three' if ly==32 else 'eight']
        return 1-window(a*v,k)/window(a,k)
    w=np.ones(8) if ly==16 else np.array([1.,2**.5,1.])
    return (1-(a*v)@w/(a@w))[...,None]

def dataset(ly,tag):
    if tag=='direct':
        d=parts(ly)
        p=[np.load(f'inverse{ly}_part{k}.npz') for k in range(2 if ly==16 else 4)]
        z,u=[chart(d[s],np.concatenate([a[s] for a in p]),ly,False) for s in ['x','y']]
        e,h,j,q=ingredients(ly,d)
        w=np.ones_like(z)
        return z,u,e[...,None],w,j,q[...,None],count(d['X'])
    else:
        seq=['bridge','rep'] if tag=='pool' else [tag]
        X=np.concatenate([np.concatenate([np.load(f'{s}{ly}_part{i}.npz')['X'] for i in range(4)]) for s in seq],1)
        x,y,r,m=[np.concatenate(t,1) for t in zip(*[read(ly,s=='rep') for s in seq])]
        z,u=[chart(o,o[...,3],ly,True) for o in [x,y]]
        w,e,h,j,q=kernel(x,y,r,m,ly,STRIPES['three' if ly==32 else 'eight'])
        return z,u,e,w*weights(x),j,q*weights(x)[j],count(X)

def count(X):return (X==3).mean(-1,keepdims=True)*8

def block(a,b):
    return a[...,None]*b[...,None,:]

def compute(d,chart=coeff,cut=1.):
    z,u,e,w,j,q,D=d
    b=chart(z);y=chart(u)
    B=block(b,b);Y=block(y,y);p=block(b[j],y)
    def damp(z):
        if cut==0:return np.zeros_like(z)
        return 1/(1+(z/cut)**4)
    f,g=damp(z),damp(u)
    n=np.concatenate([w.sum(-1,keepdims=True),(w[...,None]*b).sum(-2)],-1)
    M=(w[...,None,None]*B).sum(-3)
    A=(w[...,None,None]*(f*e+(1-f)*D)[...,None,None]*B).sum(-3)
    edge=(q[...,None,None]*(f[j][...,None,None]*B[j]+g[...,None,None]*Y-p-p.swapaxes(-2,-1))).sum(-3)
    A[j]+=edge
    H=np.concatenate([(w*e).sum(-1,keepdims=True),((w*e)[...,None]*b).sum(-2)],-1)
    def assemble(n,M):
        return np.concatenate([n[...,None,:],np.concatenate([n[...,1:,None],M],-1)],-2)
    return np.stack([assemble(H,A),assemble(n,M)],-3)

def fit(Z):
    H,N=Z.sum((0,1))
    return (H-N*H[0,0]/N[0,0])/N[0,0],N/N[0,0]

def vector(Z,c):
    a=np.r_[1,c]
    return np.einsum('...ij,i,j->...',Z,a,a)

def diff(Z,c,prev=None):
    raw=Z[...,0,0] if prev is None else vector(Z,prev)
    return contrast((-1,raw),(1,vector(Z,c)))

if __name__=='__main__':
    from pack_inverse import BETA,GAMMA
    for n in [16,32]:
        d=dataset(n,'direct')
        for cut in [0,.4,1.,np.inf]:
            Z=compute(d,cut=cut)
            A,N=fit(Z)
            print(n,cut,'g',A[0,1:].round(6),'norm',N.diagonal().round(4),'eig',np.linalg.eigvalsh(A[1:,1:]).round(5))
            if np.linalg.eigvalsh(A[1:,1:]).min()>0:
                c=np.linalg.solve(A[1:,1:],-A[0,1:])
                print('c',c.round(4),'nominal gain',[round(-a*1e6,2) for a in diff(Z,c)],'old',[round(-a*1e6,2) for a in diff(Z,[BETA,GAMMA,0])])
