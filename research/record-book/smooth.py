"""Smooth finite-size shift of the electron gas in the random phase approximation (no shell effect):
the bulk ring integrand and the bulk Hartree-Fock structure factor summed over the cell's own wave vectors, minus the bulk integrals.
E_N(smooth) - e_inf, Hartree per electron, for a list of densities."""
import sys
import numpy as np
from math import pi,sqrt
from functools import lru_cache
from heg import cell,madelung
from rpa import gl,freq,lind2,lind3
def shf(dim,q,z,kF):
    """bulk Hartree-Fock S(q); kF is the unpolarized Fermi momentum"""
    out=np.zeros_like(q)
    for s in (1,-1):
        w=(1+s*z)/2
        if w<1e-9: continue
        k=kF*(1+s*z)**(1/dim); y=np.minimum(q/(2*k),1.0)
        g=(1.5*y-0.5*y**3) if dim==3 else (2/pi)*(np.arcsin(y)+y*np.sqrt(1-y*y))
        out+=w*g
    return out
def ring(dim,q,z,kF,rslist,nf=60):
    """bulk ring correlation integrand per wave vector and per volume (Hartree) at each |q|: array [len(q),len(rs)] for r_s=1 units energies/rs^2"""
    u,w=freq(nf); out=np.zeros((len(q),len(rslist))); rs=np.array(rslist)
    kfs=[kF*(1+s*z)**(1/dim) for s in (1,-1) if 1+s*z>1e-12]
    for i,Q in enumerate(q):
        scale=max(Q*Q/2+Q*kF,1e-6)
        # the plasmon scale matters at small q and large rs: split with two maps
        U=u*scale; P=sum((lind3 if dim==3 else lind2)(Q,U,k) for k in kfs)*(4*pi/Q**2 if dim==3 else 2*pi/Q)
        for j,r in enumerate(rs):
            sc=scale*max(1.0,sqrt(r*float(P.max()))); U2=u*sc
            P2=sum((lind3 if dim==3 else lind2)(Q,U2,k) for k in kfs)*(4*pi/Q**2 if dim==3 else 2*pi/Q)
            y=r*P2; out[i,j]=0.5*((np.log1p(y)-y)*w*sc).sum()/pi/r**2
    return out
@lru_cache(None)
def qgrid(dim,z,rst,Qm,nq):
    kF=(9*pi/4)**(1/3) if dim==3 else sqrt(2)
    x=np.concatenate([[0],np.cumsum(np.ones(nq))])/nq
    q=Qm*kF*np.linspace(0.0,1,nq+1)[1:]**2
    return q,ring(dim,q,z,kF,rst)
@lru_cache(None)
def smooth(dim,lattice,N,z,rst,Qm=None):
    Qm=Qm or (7.0 if dim==3 else 14.0)
    kF=(9*pi/4)**(1/3) if dim==3 else sqrt(2); n=3/(4*pi) if dim==3 else 1/pi
    A=cell(dim,lattice,N); V=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T
    m=int(np.ceil(Qm*kF/np.linalg.norm(B,axis=1).min()*1.8))+1; g=np.arange(-m,m+1)
    # exchange needs q<=2kF(1+z)^(1/d), correlation up to Qm
    G=(np.array(np.meshgrid(*[g]*dim,indexing='ij')).reshape(dim,-1).T)@B; q=np.sqrt((G**2).sum(1)); q=q[(q>1e-9)&(q<=Qm*kF)]
    qs,cnt=np.unique(np.round(q,9),return_counts=True)
    v=lambda q:4*pi/q**2 if dim==3 else 2*pi/q
    # interpolate the ring integrand from a fine grid (smooth in sqrt q after removing the small-q power)
    qg,Rg=qgrid(dim,z,rst,Qm,220)
    from scipy.interpolate import CubicSpline
    Rq=np.array([CubicSpline(np.sqrt(qg),Rg[:,j])(np.sqrt(qs)) for j in range(len(rst))]).T
    tq=np.exp(-(qs/(0.55*Qm*kF))**6)
    # sums
    ex=0.5*(cnt*v(qs)*(shf(dim,qs,z,kF)-1)).sum()/V      # up to Qm
    # tail of (S_HF-1)=0 beyond 2 kF: exact
    ex_tot=ex+0.5*madelung(A)
    # bulk exchange (without tail) : x coefficient
    x=(-3/(4*pi)*(9*pi/4)**(1/3)*((1+z)**(4/3)+(1-z)**(4/3))/2) if dim==3 else (-4*sqrt(2)/(3*pi)*((1+z)**1.5+(1-z)**1.5)/2)
    co=((cnt*tq)[:,None]*Rq).sum(0)/V/n
    # bulk correlation on the same |q| range
    t,wt=gl(400,0,1); Q=Qm*kF*t**2; wQ=wt*2*t*Qm*kF
    RQ=np.array([CubicSpline(np.sqrt(qg),Rg[:,j])(np.maximum(np.sqrt(Q),np.sqrt(qg[0]))) for j in range(len(rst))]).T
    TQ=np.exp(-(Q/(0.55*Qm*kF))**6)
    meas=(4*pi*Q*Q/(2*pi)**3 if dim==3 else 2*pi*Q/(2*pi)**2)/n
    cb=((wQ*meas*TQ)[:,None]*RQ).sum(0)
    return dict(dx=ex_tot-x, dc=co-cb, cbulk=cb, rs=rst)
if __name__=='__main__':
    rst=(1.0,5.0,10.0,30.0,100.0)
    import time
    for dim,lat,Ns,C in ((3,'sc',(14,54,114,246,1000),None),(3,'fcc',(130,178,226),None),(2,'square',(26,58,114,242),None)):
        for N in Ns:
            t0=time.time(); r=smooth(dim,lat,N,0.0,rst); rs=np.array(rst)
            tot=(r['dx']/rs+r['dc'])*1e6
            if dim==3: lead=-(sqrt(3)/(2*N*rs**1.5)-(5.083 if lat=='fcc' else 5.264)*2/(pi*rs**2*(2*N)**(4/3)))*1e6
            else: lead=-(0.673716/(rs**1.5*N**1.25))*1e6
            print(dim,lat,N,'smooth',np.round(tot,1),'known leading form',np.round(lead,1),'%.1fs'%(time.time()-t0),flush=True)
        print('   bulk RPA',np.round(r['cbulk'],5))
