#!/usr/bin/env python3
"""Numerical tests of the two-dimensional theorem (floating point; NOT part of the proof).  python3 check/test2d.py certs2d/rs75.json [SECONDS]"""
import sys,json,time,itertools
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize
n=1/np.pi
class W2:
    def __init__(s,c,N,shape=np.eye(2)):
        s.N=N; s.eps=c['eps']; s.a,s.b,s.c,s.d,s.p,s.o,s.l,s.t=[np.array(c[k]) for k in 'abcdpolt']; s.tau,s.pw,s.eta,s.mu=[c[k] for k in ('tau','pw','eta','mu')]; s.p=s.p.copy(); s.p[abs(s.p).argmax()]+=1-s.p.sum()
        s.vol=N/n; s.C=shape*(s.vol/abs(np.linalg.det(shape)))**.5; Bk=2*np.pi*np.linalg.inv(s.C).T; m=range(-6,7); R=np.array(list(itertools.product(m,m)))@s.C; s.R=R[np.linalg.norm(R,axis=1)<16]
        qm=30.; k=int(qm/np.linalg.norm(Bk,axis=1).min())+3; g=np.arange(-k,k+1); Q=np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2); Q=Q[(Q[:,0]>0)|((Q[:,0]==0)&(Q[:,1]>0))]@Bk; q=np.linalg.norm(Q,axis=1); s.Q,s.q=Q[q<qm],q[q<qm]
        al=1/(1/s.a[:,None]+1/s.a[None]); pp=np.outer(s.p,s.p); s.al,s.pp=al,pp; s.Lq=s.q**2*(np.exp(-s.q[:,None]**2/(4*s.c))@s.l); s.w2=2*np.pi/s.q*np.einsum('ij,ijq->q',pp,erfc(s.q/(2*np.sqrt(al))[...,None])); s.Kq=(np.exp(-s.q[:,None]**2/(4*s.b))@s.o)**2
        s.cl=-(pp*2*np.sqrt(al/np.pi)).sum()/2-n*2*np.sqrt(np.pi)*(pp/np.sqrt(al)).sum()/2; Rn=np.linalg.norm(s.R,axis=1); Rn=Rn[Rn>1e-9]; s.Rn=Rn; s.Tp=(s.t*s.d/np.pi).sum()+sum((s.t*s.d/np.pi*np.exp(-s.d*x*x)).sum() for x in Rn)
        s.J=s.cl+s.eps/2*(n*s.t.sum()-s.Tp); s.kap=2.; s.eq=2*np.pi/s.vol*erfc(s.q/(2*s.kap))/s.q; s.xi=(erfc(s.kap*Rn)/Rn).sum()+2*s.eq.sum()-2*np.sqrt(np.pi)/(s.kap*s.vol)-2*s.kap/np.sqrt(np.pi); s.Sself=1+s.kb(Rn)[0].sum(); s.iu=np.triu_indices(N,1); s.inv=np.linalg.inv(s.C)
    def kb(s,r):
        u=(r/s.tau)**s.pw; A=(1-s.eta)*np.exp(-u); B=s.eta*np.exp(-s.mu*r*r); return A+B,-A*s.pw*u/r-2*s.mu*r*B,A*s.pw**2*(u*u-u)/r**2+B*(4*s.mu**2*r*r-4*s.mu)
    def D(s,r): return sum(s.pp[i,j]*erfc(np.sqrt(s.al[i,j])*r)/r for i in range(len(s.p)) for j in range(len(s.p)))
    def parts(s,X):
        X=X.reshape(s.N,2); i,j=s.iu; d=X[i]-X[j]; fr=d@s.inv; d=(fr-np.round(fr))@s.C; V=d[:,None]+s.R[None]; r=np.maximum(np.sqrt((V**2).sum(-1)),1e-9); rho=np.exp(-1j*(s.Q@X.T)); rq=rho.sum(1)
        ev=(erfc(s.kap*r)/r).sum()+(s.eq*(abs(rq)**2-s.N)).sum()-len(i)*2*np.sqrt(np.pi)/(s.kap*s.vol)+s.N*s.xi/2
        k,k1,k2=s.kb(r); S=np.full(s.N,s.Sself); t=k.sum(1); np.add.at(S,i,t); np.add.at(S,j,t); v=((k1/r)[...,None]*V).sum(1); gS=np.zeros((s.N,2)); np.add.at(gS,i,v); np.add.at(gS,j,-v); lS=np.zeros(s.N); t=k2.sum(1); np.add.at(lS,i,t); np.add.at(lS,j,t)
        c=2*s.Lq/(s.vol*s.q); z=np.conj(rho)*rq[:,None]; T=-np.imag(z).T@(c[:,None]*s.Q/s.q[:,None]); dv=-(2*s.Lq/s.vol)@(np.real(z)-1); return ev,S**-.5,gS,lS,S,T,dv,rq,r
    def __call__(s,X):
        ev,g,gS,lS,S,T,dv,_,_=s.parts(X); return ev+s.eps/2*(g*dv).sum()-0.5*(g**2*(T**2).sum(1)).sum()+s.eps**2*(-lS/S/8+3/32*(gS**2).sum(1)/S**2).sum()
    def field(s,X):
        ev,g,gS,lS,S,T,dv,_,_=s.parts(X); return g[:,None]*T/s.eps-gS/(4*S[:,None])
if __name__=="__main__":
    c=json.load(open(sys.argv[1])); TM=float(sys.argv[2]) if len(sys.argv)>2 else 40; rng=np.random.default_rng(3); T0=time.time(); w=W2(c,12); X=rng.random((12,2))@w.C; ev,g,gS,lS,S,T,dv,rq,r=w.parts(X)
    from mpmath import mp,mpf,erfc as E_,exp,sqrt,pi
    mp.dps=40; V=lambda k:[mpf(repr(x)) for x in c[k]]; A_,B_,C_,D_,P_,O_,L_,T_=[V(k) for k in 'abcdpolt']; k=max(range(len(P_)),key=lambda i:abs(P_[i])); P_[k]=1-sum(P_[:k]+P_[k+1:]); ta,pw,et,mu,ep=[mpf(repr(c[k])) for k in ('tau','pw','eta','mu','eps')]; lo=[9,9,9]
    for r_ in np.concatenate([10**rng.uniform(-4,0,60),rng.uniform(.8,3.2,250),rng.uniform(3,30,90)]):
        x=mpf(float(r_)); u=(x/ta)**pw; KA=(1-et)*exp(-u); KB=et*exp(-mu*x*x); Kb=KA+KB; lap=KA*pw**2*(u*u-u)/x**2+KB*(4*mu**2*x*x-4*mu); g_=1/sqrt(1+Kb)
        D_r=sum(y*z*E_(sqrt(a*b/(a+b))*x)/x for y,a in zip(P_,A_) for z,b in zip(P_,A_)); K_=sum(y*z*(a*b/(a+b)/pi)*exp(-a*b/(a+b)*x*x) for y,a in zip(O_,B_) for z,b in zip(O_,B_)); LT=sum(y*(a/pi)*(4*a-4*a*a*x*x)*exp(-a*x*x) for y,a in zip(L_,C_))+sum(y*a/pi*exp(-a*x*x) for y,a in zip(T_,D_))
        P__=2*ep*sum(T_)/pi*(1-g_)+ep*g_*max(LT,0)+ep**2/4*max(lap,0)/(1+Kb); q=mpf(float(rng.uniform(0,50))); E_q=sum(y*z*E_(q/(2*sqrt(a*b/(a+b)))) for y,a in zip(P_,A_) for z,b in zip(P_,A_)); w_=sum(y*exp(-q*q/(4*b)) for y,b in zip(O_,B_)); l_=sum(y*exp(-q*q/(4*b)) for y,b in zip(L_,C_))
        lo=[min(lo[0],float((D_r-P__)/D_r)),min(lo[1],float((Kb-abs(K_))/Kb)),min(lo[2],float(1-q**3*l_**2/(2*pi*E_q*w_**2)))]
    print("0 400 random points in 40 digits: smallest (D-P)/D %.2e, (Kb-|K|)/Kb %.2e, 1-L^2/(q^2 w2 K) %.2e"%tuple(lo),flush=True)
    dec=w.D(r[r<14]).sum()+(w.w2*abs(rq)**2).sum()/w.vol+12*w.cl+6*w.D(w.Rn[w.Rn<14]).sum(); print("1 identity: Ewald %.9f, formula %.9f"%(ev,dec)); h=1e-4; div=0
    for i in range(12):
        for k in range(2): Y=X.copy(); Y[i,k]+=h; Z=X.copy(); Z[i,k]-=h; div+=(w.field(Y)[i,k]-w.field(Z)[i,k])/(2*h)
    print("2 local bound by finite differences %.7f, by formula %.7f"%(ev+w.eps**2/2*(div-(w.field(X)**2).sum()),w(X))); print("3 Schur step: left %.6f >= right %.6f; q-inequality max L^2/(q^2 w K) %.5f"%(2*(w.w2*abs(rq)**2).sum()/w.vol,(g**2*(T**2).sum(1)).sum(),(w.Lq**2/(w.q**2*w.w2*w.Kq)).max()))
    tri=np.array([[1,0],[.5,3**.5/2]]); worst=(9,'')
    def rep(name,w,X):
        global worst
        e=w(X)/w.N-w.J; worst=min(worst,(e,name)); return e
    for m,sh,nm in ((3,tri,'triangular'),(4,tri,'triangular'),(6,tri,'triangular'),(3,np.eye(2),'square'),(5,np.eye(2),'square')):
        X=np.array([[i,j] for i in range(m) for j in range(m)])/m; q=W2(c,m*m,sh); print("4 %s N=%d: V/N %.5f W/N %.6f floor %.6f excess %.6f"%(nm,m*m,q.parts(X@q.C)[0]/q.N,w.J+0*0+q(X@q.C)/q.N-w.J,q.J,rep(nm,q,X@q.C)),flush=True)
    for N in (2,3,5,12,26,57):
        q=W2(c,N); lo=[9]*4
        for t in range(15 if N<50 else 4):
            U=rng.random((N,2))@q.C; lo[0]=min(lo[0],rep('random%d'%N,q,U)); Y=U.copy(); Y[1::2]=Y[::2][:len(Y[1::2])]+rng.normal(size=(N//2,2))*10**rng.uniform(-1.5,0); lo[1]=min(lo[1],rep('pairs%d'%N,q,Y)); lo[2]=min(lo[2],rep('cluster%d'%N,q,rng.normal(size=(N,2))*10**rng.uniform(-1,.5))); Y=U.copy(); Y[:,0]=0; lo[3]=min(lo[3],rep('line%d'%N,q,Y))
        print("4 N=%d smallest excess per electron: random %.4f pairs %.4f clusters %.4f lines %.4f"%(N,*lo),flush=True)
    for N in (2,3,4,5,7,12,26):
        q=W2(c,N); lo=9
        for t in range(6):
            if time.time()-T0>TM: break
            y=minimize(q,(rng.random((N,2))@q.C).ravel(),method="L-BFGS-B",options=dict(maxiter=60)); lo=min(lo,y.fun/N-q.J); worst=min(worst,(y.fun/N-q.J,'minimised%d'%N))
        print("4 N=%d after minimising over positions: excess %.6f (%.0fs)"%(N,lo,time.time()-T0),flush=True)
    print("4 smallest excess of all:",worst)
    from scipy.sparse.linalg import eigsh,LinearOperator
    q=W2(c,2); M=160; k=2*np.pi/q.C[0,0]*np.fft.fftfreq(M,1/M); K2=k[:,None]**2+k[None]**2; vq=np.where(K2>0,2*np.pi/np.sqrt(np.maximum(K2,1e-9))/q.vol,0); vr=np.real(np.fft.ifft2(vq))*M*M
    H=LinearOperator((M*M,M*M),matvec=lambda x:(np.real(np.fft.ifft2(np.fft.fft2(x.reshape(M,M))*K2))*q.eps**2+vr*x.reshape(M,M)).ravel(),dtype=float); ev=eigsh(H,k=1,which='SA',tol=1e-8)[0][0]
    print("5 two electrons at rs = %.1f: exact rs E/N = %.6f (grid %d), floor %.6f"%(1/q.eps**2,(ev+q.xi)/2,M,q.J))
