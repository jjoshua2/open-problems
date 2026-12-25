#!/usr/bin/env python3
"""Numerical tests of the theorem (floating point; NOT part of the proof).
   python3 check/test_inequality.py certs/rs100.json [SECONDS]
1 identity (1) against an independent Ewald sum; 2 step 5 against finite differences of the fields A_i; 3 inequality (4);
4 the pointwise bound  W(R) = V + (eps^2/2) sum_i (div A_i - |A_i|^2) >= N [cl + eps(1-1/N)G]  on crystals, random, pair and cluster
  configurations and after minimising W over the positions; 5 exact energy of two electrons in the box (plane waves)."""
import sys,json,time,itertools,os
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize
from scipy.sparse.linalg import eigsh,LinearOperator
n=3/(4*np.pi); s4=np.sqrt(4*np.pi)
class W:
    def __init__(s,c,N,shape=np.eye(3)):
        s.N=N; s.eps=c['eps']; s.a,s.b,s.p,s.o=[np.array(c[k]) for k in ('a','b','p','o')]; s.tau,s.pw,s.eta,s.mu=[c[k] for k in ('tau','pw','eta','mu')]
        s.p=s.p.copy(); s.p[abs(s.p).argmax()]+=1-s.p.sum(); vol=N/n; s.C=shape*(vol/abs(np.linalg.det(shape)))**(1/3); s.vol=vol; B=2*np.pi*np.linalg.inv(s.C).T
        m=range(-4,5); R=np.array(list(itertools.product(m,m,m)))@s.C; s.R=R[np.linalg.norm(R,axis=1)<11.5]
        qm=26.; k=int(qm/np.linalg.norm(B,axis=1).min())+3; g=np.arange(-k,k+1); Q=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3); Q=Q[(Q[:,0]>0)|((Q[:,0]==0)&((Q[:,1]>0)|((Q[:,1]==0)&(Q[:,2]>0))))]
        Q=Q@B; q=np.linalg.norm(Q,axis=1); k=q<qm; s.Q,s.q=Q[k],q[k]        # half space; every sum below is doubled
        f=np.exp(-s.q[:,None]**2/(4*s.a))@s.p; w=np.exp(-s.q[:,None]**2/(4*s.b))@s.o; s.fq,s.wq=f,w; s.Lq=s4*f*w
        al=1/(1/s.a[:,None]+1/s.a[None]); s.al=al; s.w0=(np.outer(s.p,s.p)*2*np.sqrt(al/np.pi)).sum(); s.Dh=2*np.pi*(s.p/s.a).sum(); s.L0=s4*s.o.sum()
        s.cl=-s.w0/2-n*s.Dh/2; s.G=n*s.L0/2; s.J=s.cl+s.eps*(1-1/N)*s.G
        s.kap=2.2; Rn=np.linalg.norm(s.R,axis=1); Rn=Rn[Rn>1e-9]; s.Rn=Rn; s.eq=4*np.pi/s.vol*np.exp(-s.q**2/(4*s.kap**2))/s.q**2
        s.xi=(erfc(s.kap*Rn)/Rn).sum()+2*s.eq.sum()-np.pi/(s.kap**2*s.vol)-2*s.kap/np.sqrt(np.pi)
        s.Sself=1+s.kb(Rn)[0].sum(); s.iu=np.triu_indices(N,1); s.inv=np.linalg.inv(s.C)
    def kb(s,r):
        u=(r/s.tau)**s.pw; A=(1-s.eta)*np.exp(-u); B=s.eta*np.exp(-s.mu*r*r)
        return A+B,-A*s.pw*u/r-2*s.mu*r*B,A*((s.pw*u/r)**2-s.pw*(s.pw+1)*u/r**2)+B*(4*s.mu**2*r*r-6*s.mu)
    def D(s,r): return sum(s.p[i]*s.p[j]*erfc(np.sqrt(s.al[i,j])*r)/r for i in range(len(s.p)) for j in range(len(s.p)))
    def parts(s,X,full=False):
        X=X.reshape(s.N,3); i,j=s.iu; d=X[i]-X[j]; fr=d@s.inv; d=(fr-np.round(fr))@s.C; V=d[:,None]+s.R[None]; r=np.maximum(np.sqrt((V**2).sum(-1)),1e-9)
        rho=np.exp(-1j*(s.Q@X.T)); rq=rho.sum(1)
        ve=(erfc(s.kap*r)/r).sum(); ev=ve+(s.eq*(abs(rq)**2-s.N)).sum()-len(i)*np.pi/(s.kap**2*s.vol)+s.N*s.xi/2     # Ewald
        k,k1,k2=s.kb(r); near=r<9; S=np.full(s.N,s.Sself); t=k.sum(1); np.add.at(S,i,t); np.add.at(S,j,t); v=((k1/r)[...,None]*V).sum(1); gS=np.zeros((s.N,3)); np.add.at(gS,i,v); np.add.at(gS,j,-v)
        lS=np.zeros(s.N); t=k2.sum(1); np.add.at(lS,i,t); np.add.at(lS,j,t)
        c=2*s.Lq/(s.vol*s.q); z=np.conj(rho)*rq[:,None]; T=-np.imag(z).T@(c[:,None]*s.Q/s.q[:,None]); dv=-(2*s.Lq/s.vol)@(np.real(z)-1); g=S**-.5
        return ev,g,gS,lS,S,T,dv,rq,r
    def __call__(s,X):
        ev,g,gS,lS,S,T,dv,_,_=s.parts(X); return ev+s.eps/2*(g*dv).sum()-0.5*(g**2*(T**2).sum(1)).sum()+s.eps**2*(-lS/S/8+3/32*(gS**2).sum(1)/S**2).sum()
    def field(s,X):
        ev,g,gS,lS,S,T,dv,_,_=s.parts(X); return g[:,None]*T/s.eps-gS/(4*S[:,None])                                # grad g/(2g) = -grad S/(4S)
def crystal(kind,m):
    b={'bcc':[[0,0,0],[.5,.5,.5]],'fcc':[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]],'sc':[[0,0,0]]}[kind]; return np.array([[x+i,y+j,z+k] for i in range(m) for j in range(m) for k in range(m) for x,y,z in b])/m
if __name__=="__main__":
    c=json.load(open(sys.argv[1])); TM=float(sys.argv[2]) if len(sys.argv)>2 else 60; rng=np.random.default_rng(7); T0=time.time()
    from mpmath import mp,mpf,erfc as E_,exp,sqrt,pi
    mp.dps=40; P_=[mpf(repr(x)) for x in c['p']]; k=max(range(len(P_)),key=lambda i:abs(P_[i])); P_[k]=1-sum(P_[:k]+P_[k+1:]); A_,B_,O_=[[mpf(repr(x)) for x in c[k]] for k in ('a','b','o')]; ta,pw,et,mu,ep=[mpf(repr(c[k])) for k in ('tau','pw','eta','mu','eps')]; nn=3/(4*pi); lo=[9,9]
    for r in np.concatenate([10**rng.uniform(-4,0,150),rng.uniform(.8,3.2,500),rng.uniform(3,30,150)]):
        r=mpf(float(r)); u=(r/ta)**pw; KA=(1-et)*exp(-u); KB=et*exp(-mu*r*r); Kb=KA+KB; lap=KA*(pw**2*u**2-pw*(pw+1)*u)/r**2+KB*(4*mu**2*r**2-6*mu)
        D=sum(x*y*E_(sqrt(a*b/(a+b))*r)/r for x,a in zip(P_,A_) for y,b in zip(P_,A_)); K=sum(x*y*(a*b/(a+b)/pi)**1.5*exp(-a*b/(a+b)*r*r) for x,a in zip(O_,B_) for y,b in zip(O_,B_)); L=sqrt(4*pi)*sum(x*y*(a*b/(a+b)/pi)**1.5*exp(-a*b/(a+b)*r*r) for x,a in zip(P_,A_) for y,b in zip(O_,B_))
        g=1/sqrt(1+Kb); P=ep*nn*sqrt(4*pi)*sum(O_)*(1-g)+ep*g*max(L,0)+ep**2/4*max(lap,0)/(1+Kb); lo=[min(lo[0],float((D-P)/D)),min(lo[1],float((Kb-abs(K))/Kb))]
    print("0 800 random distances in 40 digits: smallest (D-P)/D %.2e, smallest (Kb-|K|)/Kb %.2e"%tuple(lo),flush=True)
    w=W(c,14); X=rng.random((14,3))@w.C; ev,g,gS,lS,S,T,dv,rq,r=w.parts(X); F=w.fq**2
    dec=w.D(r[r<11]).sum()+(4*np.pi*F/w.q**2*abs(rq)**2).sum()/w.vol+14*w.cl+7*w.D(w.Rn).sum(); print("1 identity: Ewald %.9f, formula (1) %.9f"%(ev,dec))
    h=1e-4; div=0
    for i in range(14):
        for k in range(3):
            Y=X.copy(); Y[i,k]+=h; Z=X.copy(); Z[i,k]-=h; div+=(w.field(Y)[i,k]-w.field(Z)[i,k])/(2*h)
    A=w.field(X); print("2 step 5: V+eps^2/2(div A-|A|^2) by finite differences %.7f, by formula %.7f"%(ev+w.eps**2/2*(div-(A**2).sum()),w(X)))
    print("3 inequality (4): left %.6f >= right %.6f"%(2*(4*np.pi*F/w.q**2*abs(rq)**2).sum()/w.vol,(g**2*(T**2).sum(1)).sum()))
    worst=(9,'')
    def rep(name,w,X):
        global worst
        e=w(X)/w.N; worst=min(worst,(e-w.J,name)); return e
    for kind,m in (('bcc',2),('bcc',3),('fcc',2),('sc',2),('sc',3)):
        X=crystal(kind,m); q=W(c,len(X)); print("4 %s N=%d: V/N %.5f W/N %.6f floor %.6f excess %.6f"%(kind,len(X),q.parts(X@q.C)[0]/q.N,rep(kind,q,X@q.C),q.J,rep(kind,q,X@q.C)-q.J),flush=True)
    for N in (2,3,14,54):
        q=W(c,N); lo=[9]*4
        for t in range(12 if N<54 else 4):
            U=rng.random((N,3))@q.C; lo[0]=min(lo[0],rep('random%d'%N,q,U)-q.J); Y=U.copy(); Y[1::2]=Y[::2][:len(Y[1::2])]+rng.normal(size=(N//2,3))*10**rng.uniform(-1.5,0); lo[1]=min(lo[1],rep('pairs%d'%N,q,Y)-q.J)
            Y=rng.normal(size=(N,3))*10**rng.uniform(-1,.3); lo[2]=min(lo[2],rep('cluster%d'%N,q,Y)-q.J); Y=U.copy(); Y[:,0]*=0; lo[3]=min(lo[3],rep('plane%d'%N,q,Y)-q.J)
        print("4 N=%d smallest excess (W-floor)/N: random %.4f pairs %.4f clusters %.4f planes %.4f"%(N,*lo),flush=True)
    for N,sh in ((2,'c'),(4,'c'),(14,'c'),(8,'c'),(3,'c'),(6,'c')):
        q=W(c,N); lo=9
        for t in range(4 if N<8 else 2):
            if time.time()-T0>TM: break
            X=rng.random((N,3))@q.C; y=minimize(q,X.ravel(),method="L-BFGS-B",options=dict(maxiter=60 if N<14 else 25)); lo=min(lo,y.fun/N-q.J); worst=min(worst,(y.fun/N-q.J,'minimised%d'%N))
        print("4 N=%d after minimising W over positions: excess %.6f  (%.0fs)"%(N,lo,time.time()-T0),flush=True)
    q=W(c,54); X=rng.random((54,3))@q.C; e=q(X); e0=e; T1=time.time(); acc=0; st=.8; tr=0
    while time.time()-T1<TM/2:
        i=rng.integers(54); Y=X.copy(); Y[i]+=rng.normal(size=3)*st; tr+=1; f=q(Y)
        if f<e: X,e=Y,f; acc+=1; st=min(1.5,st*1.1)
        else: st=max(.05,st*.99)
    worst=min(worst,(e/54-q.J,'moves54')); print("4 N=54 random start, %d single moves (%d accepted): excess %.4f -> %.4f"%(tr,acc,e0/54-q.J,e/54-q.J),flush=True)
    print("4 smallest excess of all:",worst)
    # two electrons: rs*H = eps^2 k^2 + v_E(r) + xi in the relative coordinate, total momentum 0, spatially symmetric state
    q=W(c,2); Lb=q.C[0,0]; M=36; e2=q.eps**2; k=2*np.pi/Lb*np.fft.fftfreq(M,1/M); K=np.stack(np.meshgrid(k,k,k,indexing='ij'),-1); K2=(K**2).sum(-1); vq=np.where(K2>0,4*np.pi/np.maximum(K2,1e-9)/q.vol,0)
    vr=np.real(np.fft.ifftn(vq))*M**3
    H=LinearOperator((M**3,M**3),matvec=lambda x:(np.real(np.fft.ifftn(np.fft.fftn(x.reshape(M,M,M))*K2))*e2+vr*x.reshape(M,M,M)).ravel(),dtype=float)
    ev=eigsh(H,k=1,which='SA',tol=1e-7)[0][0]; print("5 two electrons at rs = 1/eps^2 = %.1f: exact rs E/N = %.6f, floor %.6f (Coulomb cut at the grid, M=%d)"%(1/e2,(ev+q.xi)/2,q.J,M))
