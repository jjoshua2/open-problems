"""Exact second and third order in the interaction, closed-shell 2D gas, square cell, spin-orbital Goldstone sums.
E = E_HF + E2 + rs E3 + O(rs^2) (hartree per electron) at fixed N."""
import numpy as np, sys
from mp2 import second, hf
def orders(n,M):
    nu=n//2; g=np.arange(-M,M+1); a,b=np.meshgrid(g,g,indexing='ij'); m=np.stack([a.ravel(),b.ravel()],1); e=(m**2).sum(1); m=m[np.lexsort((m[:,1],m[:,0],e))]; e=(m**2).sum(1); keep=e<=M*M; m=m[keep]
    occ=m[:nu]; vir=m[nu:]; eF=(occ**2).sum(1).max()
    def v(q): s=(q**2).sum(-1); return np.where(s>0,1/np.sqrt(np.where(s>0,s,1)),0.)
    en=lambda k:(k**2).sum(-1); f=lambda k:-v(k[...,None,:]-occ).sum(-1)
    isv=lambda k:(en(k)>eF)&(en(k)<=M*M)
    def V(p,sp,q,sq,r,sr,s,ss):  # <pq||rs> with momentum conserved
        return v(p-r)*(sp==sr)*(sq==ss)-v(p-s)*(sp==ss)*(sq==sr)
    def T(i,si,j,sj,a,sa,b,sb): D=en(i)+en(j)-en(a)-en(b); ok=isv(a)&isv(b); return np.where(ok,V(a,sa,b,sb,i,si,j,sj)/np.where(ok,D,1),0.)
    E2=E3pp=E3hh=E3ph=E3f=0.; O=[(k,s) for k in occ for s in (0,1)]
    for i,si in O:
        for j,sj in O:
            for sa in (0,1):
                sb=si+sj-sa
                if sb not in (0,1): continue
                a=vir; b=i+j-a; t=T(i,si,j,sj,a,sa,b,sb); x=V(a,sa,b,sb,i,si,j,sj)
                E2+=.25*(t*x).sum(); E3f+=.25*(t*t*(f(a)+f(b)-f(i)-f(j))).sum()
                w=np.flatnonzero(t)
                if si==0:   # overall spin flip counted by the factor 2 below
                  for sc in (0,1):
                    sd=si+sj-sc
                    if sd not in (0,1): continue
                    c=vir; d=i+j-c; tc=T(i,si,j,sj,c,sc,d,sd); wc=np.flatnonzero(tc); A,C=a[w][:,None],c[wc][None]; B,D_=b[w][:,None],d[wc][None]
                    E3pp+=2*.125*t[w]@V(A,sa,B,sb,C,sc,D_,sd)@tc[wc]
                for k,sk in O:
                    l=i+j-k; sl=si+sj-sk
                    if sl in (0,1) and en(l)<=eF: E3hh+=.125*(t*V(k,sk,l,sl,i,si,j,sj)*T(k,sk,l,sl,a,sa,b,sb)).sum()
                    # ring: t_ij^ab <kb||cj> t_ik^ac, c = i+k-a = k+b-j
                    c=i+k-a; sc=si+sk-sa
                    if sc in (0,1): E3ph+=(t*V(k,sk,b,sb,c,sc,j,sj)*T(i,si,k,sk,a,sa,c,sc)).sum()
    # units: v = u/(L^2) 2pi L/(2pi) = u/L ; D in (2pi/L)^2/2 ; L = rs sqrt(pi n)
    k2=2*np.pi**2; Lr=np.sqrt(np.pi*n)
    return E2/k2/n,np.array([E3pp,E3hh,E3ph,E3f])*Lr/k2**2/n
if __name__=='__main__':
    n=int(sys.argv[1])
    for M in [int(x) for x in sys.argv[2:]]: e2,e3=orders(n,M); print(n,M,'E2',round(e2,6),'check',round(second(n,M),6),'E3 pp hh ph f',e3.round(6),'sum',round(e3.sum(),6),flush=True)
