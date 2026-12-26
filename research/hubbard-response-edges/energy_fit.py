"""Optimize a bounded correction on the same partial sums as distill.py, with energy labels."""
import numpy as np
from distill import design,source
from joint import data,kernel,cost,contrast,local
from analyze import save

def build(ly,tag,seed):
    x,y,r,m=data(ly,seed)
    if ly==32 and seed==701:
        x=source(32,701)
        # The local energy at y does not enter any feature or energy in this file.
        logs=np.load('training_edges.npz')['logs_and_signs']
        y=np.concatenate([logs,np.full_like(logs[...,:1],np.nan)],-1)
    _,_,bx,t=design(x,tag)
    _,_,by,_=design(y,tag)
    k=kernel(x,y,r,m,ly,t)
    return k,bx[...,1:],by[...,1:]

def fit(k,X,Y):
    w,e,_,j,c=k
    p=w/w.sum()
    u=e-(p*e).sum()
    def mean(x):return np.einsum('ijk,ijkf->f',p,x)
    mu=mean(X)
    scale=np.sqrt(mean((X-mu)**2)).clip(min=1.e-8)
    x=(X-mu)/scale
    h=x[j]-(Y-mu)/scale
    def quad(v,t):return np.einsum('ijk,ijkf,ijkg->fg',v,t,t)
    g=mean(x*u[...,None])
    # Use the sign-agnostic edge cost and absolute diagonal curvature.
    A=quad(abs(c)/w.sum(),h)+quad(p*abs(u),x)
    b=np.linalg.solve(A+.10*A.trace()/len(mu)*np.eye(len(mu)),g)
    b/=max(1.,np.sqrt(b@quad(p,x)@b)/.03)
    return mu,scale,b

def report(ly,tag):
    par=fit(*build(ly,tag,701))
    def f(x):
        mu,sc,b=par
        return 1.-.10*np.tanh(((x-mu)/sc)@b/.10)
    out=[]
    for seed in (701,(735,791),933):
        k,x,y=build(ly,tag,seed)
        b=cost(k,np.ones_like(x[...,0]),np.ones_like(y[...,0]))
        v=cost(k,f(x),f(y))
        d,se,worst=contrast((-1,b),(1,v))
        n,w,u,c=v.sum((0,1))
        up=(n+u-c)/w-b[...,0].sum()/b[...,1].sum()
        out.append(dict(ly=ly,partial=tag,seed='reused' if isinstance(seed,tuple) else seed,
                    delta=d,se=se,upper=up,worst_delete=worst))
        print(ly,tag,seed,round(1.e6*d,2),round(1.e6*se,2),round(1.e6*up,2))
    return out
if __name__=='__main__':
    save('energy_fit.csv',[x for ly in (16,32) for tag in ('even','two','root2') for x in report(ly,tag)])
