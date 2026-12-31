"""Equilibrated configurations of the projected Dirac state on large kagome cells.  A random start is singular to machine precision there, so the chains first sample the state with a smeared Fermi edge, then a sharp one."""
import sys, time, numpy as np, pair
def soft(L,M,T,ax=1,ay=-1):
    c=pair.dirac(L,M,ax,ay); b=pair.kagome(L,M); N=c.N; h=np.zeros((N,N))
    for i,j,x,y,s,r,dx,dy in b:
        g=(-1)**x if (s,r,dx,dy) in((2,0,0,1),(0,1,1,-1)) else 1
        if x+dx>=L: g*=ax
        if y+dy>=M or y+dy<0: g*=ay
        h[i,j]-=g; h[j,i]-=g
    e,v=np.linalg.eigh(h); mu=(e[N//2-1]+e[N//2])/2; n=1/(1+np.exp((e-mu)/T)); return pair.Cell(N,np.stack([c.bi,c.bj],1),1.,(v*n)@v.T*N/2)
def warm(L,M,C,seed,n=(15,10,10,10,20)):
    x=pair.dirac(L,M).start(C,seed)
    for k,(e,b) in enumerate(zip((2.,1.,.4,.1,1e-3),n)):
        c=soft(L,M,e); x,o,a,_=c.run(x,pair.HOST,seed*10+k,b,2,1,0,mode=0); print(e,"E/N",(o[:,-1,0]/c.N).round(4)[:4],a.mean().round(3),flush=True)
    return pair.dirac(L,M),x
