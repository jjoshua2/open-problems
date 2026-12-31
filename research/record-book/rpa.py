"""RPA correlation energy of the electron gas: exact sums for a finite cell (closed shells at Gamma), and the bulk limit.
E_c/N in Hartree at density rs. Used for the size correction: E_N - e_inf ~ HF(N)-HF(inf) + RPA(N)-RPA(inf)."""
import sys
import numpy as np, math
from math import pi, sqrt
from heg import cell
from functools import lru_cache
def gl(n,a,b):
    x,w=np.polynomial.legendre.leggauss(n); return 0.5*(b-a)*x+0.5*(b+a),0.5*(b-a)*w
def freq(n=40):
    """u = s*x/(1-x), half line"""
    x,w=gl(n,0,1); return x/(1-x),w/(1-x)**2
def occ(dim,lattice,N,ns):
    A=cell(dim,lattice,N); V=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T
    m=int(5+ns**(1/dim)); n=np.arange(-m,m+1)
    K=(np.array(np.meshgrid(*[n]*dim,indexing='ij')).reshape(dim,-1).T)
    k=K@B; k2=(k**2).sum(1); o=np.argsort(k2,kind='stable')
    return K[o][:ns],B,V
def rpa_cell(dim,lattice,N,nu,nd,rslist,qmax=5.0,nf=32,part=None):
    """returns dict rs -> sum over q<=qmax*kF of per-electron RPA energy (Ha); q in units of the unpolarized kF"""
    kF=(9*pi/4)**(1/3) if dim==3 else sqrt(2)
    sets=[]
    for ns in (nu,nd):
        if ns: K,B,V=occ(dim,lattice,N,ns); sets.append(K)
    m=int(np.ceil(qmax*kF/np.linalg.norm(B,axis=1).min()*1.8))+1; n=np.arange(-m,m+1)
    G=(np.array(np.meshgrid(*[n]*dim,indexing='ij')).reshape(dim,-1).T); q=G@B; q2=(q**2).sum(1)
    sel=(q2>1e-12)&(q2<=(qmax*kF)**2); G=G[sel];q=q[sel];q2=q2[sel]
    # symmetry reduction: cubic (all 3D cells here) or square lattices: sort |components|; triangular: keep half
    if dim==3 or lattice=='square': key=np.round(np.sort(np.abs(q),axis=1),6)
    else: key=np.round(np.where((G[:,:1]>0)|((G[:,:1]==0)&(G[:,1:2]>0)),q,-q),6)
    _,idx,cnt=np.unique(key,axis=0,return_index=True,return_counts=True)
    u,w=freq(nf)
    E={rs:0.0 for rs in rslist}; perq=[]
    for a,c in zip(idx,cnt):
        g=G[a]; Q2=q2[a]; v=(4*pi/Q2 if dim==3 else 2*pi/sqrt(Q2))/V
        scale=max(Q2/2+sqrt(Q2)*kF,0.2); U=u*scale; P=np.zeros(nf)
        for K in sets:
            S=set(map(tuple,K)); kk=K@B; e=0.5*(((kk+q[a])**2).sum(1)-(kk**2).sum(1))
            keep=np.array([tuple(x) not in S for x in (K+g)]); e=e[keep]
            if len(e): P+=(2*e[:,None]/(e[:,None]**2+U[None]**2)).sum(0)
        P*=v
        for rs in rslist:
            y=rs*P; f=np.log1p(y)-y
            E[rs]+=c*0.5*(f*w*scale).sum()/pi/rs**2/N
    return E
def lind3(q,u,kf):
    """sum over k occ (all, no Pauli needed by antisymmetry) of 2e/(e^2+u^2) per volume for one spin, 3D; e=q^2/2+k.q"""
    # standard: P(q,iu) = kf/(2 pi^2) * [...]  per spin, with v_F units
    x=q/(2*kf); y=u/(q*kf)
    r2=x*x+y*y
    if x>30 or True:
        a=(1+y*y-x*x)/(4*x)*np.log1p(4*x/((1-x)**2+y*y)); b=y*(np.arctan((1+x)/y)+np.arctan((1-x)/y))
        P=kf/(4*pi**2)*(1+a-b)
    n=kf**3/(6*pi**2); e=q*q/2
    asym=n*2*e/(e*e+u*u)                 # leading high-frequency / large-q form
    return np.where(r2>400,asym*(1+0*u),P)
def lind2(q,u,kf):
    x=q/(2*kf); y=u/(q*kf)
    z=(x+1j*y)
    # 2D: chi/N0 = 1 - Re sqrt((x+iy)^2-1)/x
    s=np.sqrt(z*z-1); s=np.where(s.real<0,-s,s)
    P=(1-s.real/x)/(2*pi); n=kf**2/(4*pi); e=q*q/2; return np.where(x*x+y*y>1e6,n*2*e/(e*e+u*u),P)
def rpa_bulk(dim,z,rslist,qmax=5.0,nq=120,nf=48):
    kF=(9*pi/4)**(1/3) if dim==3 else sqrt(2)
    n=3/(4*pi) if dim==3 else 1/pi
    kfs=[kF*(1+s*z)**(1/dim) for s in (1,-1) if 1+s*z>1e-12]
    x,wx=gl(nq,0,1); Qm=qmax*kF; Q=Qm*x**2; wQ=wx*2*x*Qm
    u,w=freq(nf); E={rs:0.0 for rs in rslist}
    for q,wq in zip(Q,wQ):
        scale=max(q*q/2+q*kF,1e-6); U=u*scale
        P=sum((lind3 if dim==3 else lind2)(q,U,kf) for kf in kfs)*(4*pi/q**2 if dim==3 else 2*pi/q)
        meas=wq*(4*pi*q*q/(2*pi)**3 if dim==3 else 2*pi*q/(2*pi)**2)/n
        for rs in rslist:
            y=rs*P; f=np.log1p(y)-y; E[rs]+=meas*0.5*(f*w*scale).sum()/pi/rs**2
    return E
if __name__=='__main__':
    rs=[1,2,5,10,20,50]
    b=rpa_bulk(3,0,rs,qmax=12,nq=200); print('3D bulk RPA',{k:round(v,5) for k,v in b.items()},'expected rs1 -0.0788 rs2 -0.0618 rs5 -0.0423 rs10 -0.0307')
    b=rpa_bulk(2,0,rs,qmax=30,nq=300); print('2D bulk RPA',{k:round(v,5) for k,v in b.items()})
    for n in (14,54,114): print(n,{k:round(v,6) for k,v in rpa_cell(3,'sc',n,n//2,n//2,rs,qmax=5).items()}, {k:round(v,6) for k,v in rpa_bulk(3,0,rs,qmax=5).items()})
