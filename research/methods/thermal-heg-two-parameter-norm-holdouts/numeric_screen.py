import numpy as np
from scipy.special import iv
from scipy.optimize import minimize
from scipy.integrate import cumulative_simpson
from math import pi
import time
np.seterr(all='ignore')
T0=(9*pi/32)**(2/3)/2;n=3/(32*pi);T=T0;beta=1/T;GCOUP=1.0
z=np.r_[np.arange(0,4.00001,.025),np.arange(4.05,10.0001,.05)]
q=np.r_[np.arange(0,1.500001,.0005),np.arange(1.50125,3.00001,.00125),np.arange(3.005,12.0001,.005),np.arange(12.03,45.0001,.03)]
zh=np.diff(z);qh=np.diff(q);V=4*pi/3*np.diff(z**3);DQ=np.diff(q**3)/(6*pi*pi)
k=np.arange(0,18.00001,.02);kh=.02;cutidx=np.arange(60,180,2);cut=k[cutidx]
J=np.sinc(k[:,None]*z[None,:]/pi)
# Integrate radial piecewise quadratic spatial kernels via 8 point exact-high-accuracy Gauss per cell.
xx,ww=np.polynomial.legendre.leggauss(8);zz=(z[:-1,None]+z[1:,None])/2+zh[:,None]*xx/2
wz=ww*zh[:,None]/2*4*pi*zz**2
Zmat=np.sinc(q[:,None]*zz.ravel()[None,:]/pi)*wz.ravel()[None,:]
X=(zz-z[:-1,None])/zh[:,None]
# Constant momentum shell integrals by endpoint anti-derivative, including q=0.
def mk_shell():
 a=np.zeros((len(z),len(qh)));a[0]=DQ
 for i,r in enumerate(z[1:],1):
  # Exact difference; sufficiently accurate float surrogate (not cert).
  F=(np.sin(q*r)-q*r*np.cos(q*r))/(2*pi*pi*r**3)
  a[i]=np.diff(F)
 return a
Qmat=mk_shell()
momq=np.diff(q**5)/(30*pi*pi)
def hull(rho,e,w0):
 mass=np.maximum(0,w0-e);m=rr=0;i=0;inds=[];ts=[]
 while i<len(e):
  sl=(mass[i:]-m)/(rho[i:]-rr);j=i+np.argmax(sl);t=sl[j-i]
  if t<=0:break
  inds.append(j);ts.append(t);m=mass[j];rr=rho[j];i=j+1
 if not ts:return None
 ts=np.r_[ts,0.];inds=np.array(inds)
 lam=1+sum(ts[0]**(p-1) for p in range(2,11))
 d=sum(ts[:-1]**(p-1)-ts[1:]**(p-1) for p in range(2,11))
 c=sum(np.sum((ts[:-1]**(p-1)-ts[1:]**(p-1))*e[inds]+(p-1)/p*(ts[:-1]**p-ts[1:]**p)*rho[inds]) for p in range(2,11))
 return inds,d,lam,c
def simp(w):
 arr=(w[0:-2:2]+4*w[1:-1:2]+w[2::2])*kh/3
 return np.cumsum(arr[::-1],axis=0)[::-1][cutidx//2]
kl=k[:-2:2];kr=k[2::2]
def setcase(g,tau):
 global T,beta,GCOUP,err
 T=T0*tau;beta=1/T;GCOUP=g
 err=np.cumsum((2*kh**5/180*24*16*6*(kr+.5)**2*np.exp(-(kl-.5)**2/(1.88*tau))/(2*pi*pi))[::-1])[::-1][cutidx//2]
setcase(1,1)
G1=np.arange(0,15.00001,.25);gw1=np.r_[1, np.full(len(G1)-1,2)]*.25/np.sqrt(2*pi)
G2=np.arange(0,24.00001,.2);gw2=np.r_[1, np.full(len(G2)-1,2)]*.2/np.sqrt(2*pi)
def endpoint_be(v,ga,d):
 kap=(1-d)/(ga*v)
 m=np.arange(13)
 co=iv(m[None,:],kap[:,None])*np.exp(-m[None,:]**2*v[:,None]/(2*d));co[:,1:]*=2
 Z=co.sum(axis=1);L=-.5*np.log(d)-kap+np.log(Z)
 return v*L,co/Z[:,None]
def boundB(Ps,Pk):
 s0=(Ps*wz).sum();k0=(Pk*wz).sum()
 S=Zmat@Ps.ravel();K=Zmat@Pk.ravel()
 sE=(Ps*wz*zz**2).sum()/3*qh*qh/8;kE=(Pk*wz*zz**2).sum()/3*qh*qh/8
 sL=np.minimum(S[:-1],S[1:])-sE;sU=np.maximum(S[:-1],S[1:])+sE
 kL=np.minimum(K[:-1],K[1:])-kE;kU=np.maximum(K[:-1],K[1:])+kE
 lo=np.maximum(0,2*np.array([s0+sL+k0-kU,s0-sU+k0-kU]))
 hi=np.maximum(lo,2*np.array([s0+sU+k0-kL,s0-sL+k0-kL]));return lo,hi
def choose(B,t,d):
 lo,hi=B
 C=np.minimum(t/(1+t*hi),np.where(hi>0,(1-d)/hi,np.inf));return C
def vars(C):
 S=C.sum(axis=0);D=C[0]-C[1];c0=DQ@S;err=momq@S*zh**2/8
 res=[]
 for y in (Qmat@D,-Qmat@S):
  res.append((np.maximum(0,c0+np.minimum(y[:-1],y[1:])-err), c0+np.maximum(y[:-1],y[1:])+err))
 return res
def opt(P, norm=False):
 mu,R,gs,gK,d1,d2,eps2,w0=P
 if not(-.2<mu<.35 and 1.2<R<1.6 and .3<gs<1.3 and .3<gK<1.4 and .3<d1<.95 and .02<d2<.5 and .3<eps2<1.7 and .003<w0<.04):return 10.
 f=1/(1+np.exp(beta*(k*k/2-mu)));g=np.sqrt(f*(1-f));wk=k*k/(2*pi*pi)
 wf=f*wk;wg=g*wk
 bins=kh*(k[:-1]**2)/(2*pi*pi)*f[1:]**2
 e=4*(simp(wf)+err)-2*np.array([sum(bins[j:])for j in cutidx])
 rho=cut**3/(3*pi*pi);hh=hull(rho,e,w0)
 if hh is None:return 10.
 inds,d,lam,c=hh
 full=np.array([kh*(wg[:-1]@J[:-1]),kh*(wf[:-1]@J[:-1])])
 hs=simp(wg[:,None]*J)
 # Modified K kernel and rebate for norm completion experiment.
 if norm:
  fh=simp(wf[:,None]*J);full[1]-=(d/(2*lam))@fh[inds]
  wt=sum(v*(np.arange(len(bins))>=cutidx[i])for i,v in zip(inds,d))
  c-=(2*wt-wt*wt/lam)@bins
 m2=kh*np.array([np.sum(wg[:-1]*k[:-1]**2),np.sum(wf[:-1]*k[:-1]**2)])/3
 arr=[]
 for i,ga in enumerate((gs,gK)):
  x,y=full[i,:-1],full[i,1:]
  good=x*y>0
  pe=zh*zh*m2[i]/8
  l=np.where(good,np.maximum(0,np.abs(x)-pe),0);r=np.where(good,np.maximum(0,np.abs(y)-pe),0)
  good=(l>0)&(r>0)
  if i==1:good&=z[:-1]>=.2-1e-10
  l=np.where(good,l,0);r=np.where(good,r,0)
  p=lam*(l[:,None]*(1-X)+r[:,None]*X)**2
  if i==0:
   h0,h1=hs[inds,:-1],hs[inds,1:];hgood=h0*h1>0
   errz=err[inds,None]*np.exp(z[None,:]/2)
   ml=np.maximum(0,np.abs(h0)-errz[:,:-1]);mr=np.maximum(0,np.abs(h1)-errz[:,1:])
   low=np.where(hgood,np.maximum(0,np.minimum(ml,mr)-pe),0)
   credit=np.minimum(d@low**2,lam*np.minimum(l,r)**2);c-=4*(credit@V);p-=credit[:,None]
  arr.append(ga*p)
 Ps,Pk=arr;As=(Ps*wz).sum(axis=1)/V;Ak=(Pk*wz).sum(axis=1)/V
 B=boundB(Ps,Pk);arg=R*q;j=np.ones_like(arg);j[1:]=3*(np.sin(arg[1:])-arg[1:]*np.cos(arg[1:]))/arg[1:]**3
 u=np.where(j[:-1]*j[1:]>0,np.maximum(0,np.minimum(abs(j[:-1]),abs(j[1:]))-R*R*qh*qh/40),0)**2*beta*2*pi*GCOUP/q[1:]**2
 C=choose(B,np.array([u,u]),d1);det=.5*np.sum(DQ*np.log(1-C*B[0]))
 vari=vars(C);term1=0;Bps=[];datas=[];bs=[]
 for i,(A,P,(vl,vu),ga)in enumerate(zip([As,Ak],[Ps,Pk],vari,[gs,gK])):
  act=A>1e-30;v=np.where(act,vl,1);vv=np.where(act,vu,1)
  if np.any((i==0)&act&(vl<=0)):return 10.
  eligible=act&(vl>(.08 if i==1 else 0))
  vlc=np.where(eligible,v,1);vuc=np.where(eligible,vv,1)
  L,co=endpoint_be(vlc,ga,d1);U,cu=endpoint_be(vuc,ga,d1)
  w=np.maximum(L,U)+ (vuc-vlc)**2/(16*vlc)
  if i:
   coeff=np.minimum(vlc[:,None]*co[:,1:9],vuc[:,None]*cu[:,1:9]);coeff=np.where(eligible[:,None],coeff,0)
   for mask in [act&~eligible&(vl>0)]:
    if np.any(mask):
     def mk(x):
      t=np.cos(np.sqrt(x[:,None])*G1);kap=(1-d1)/(ga*x)
      val=np.sum(gw1*np.exp(-d1*G1**2/2-kap[:,None]*(1-t)),axis=1)
      # include actual (small) strip + tail errors
      m0=np.exp(2*d1+kap*(np.cosh(2*np.sqrt(x))-1))/np.sqrt(d1)
      return x*np.log(val+2*m0/np.expm1(4*pi/.25)+2*.25*np.exp(-d1*15.25**2/2)/(1-np.exp(-d1*(2*15.25*.25+.25**2)/2))/np.sqrt(2*pi))
     w[mask]=np.maximum(mk(v[mask]),mk(vv[mask]))+(vv[mask]-v[mask])**2/(16*v[mask])
   mask=act&(vl==0);w[mask]=vv[mask]*np.log(1/np.sqrt(d1))
   curv=coeff@np.arange(1,9)**2;b=eps2*A*curv/(1-d1)
  else:
   coeff=np.minimum(vlc[:,None]/vuc[:,None]*co[:,1:],cu[:,1:]);coeff=np.where(eligible[:,None],coeff,0)
   if np.any(coeff.sum(axis=1)>=.5):return 10.
   curv=coeff@np.arange(1,13)**2;b=eps2*A*vuc*curv/(1-d1)
   coeff=np.c_[1-coeff.sum(axis=1),coeff]
  b=np.where(eligible,b,0);bp=P*np.where(A>1e-30,b/A,0)[:,None]
  term1+=2*np.sum(V*A*w)/(1-d1);Bps.append(bp);datas.append((coeff,vuc,A));bs.append(b)
 B2=boundB(*Bps);rest=np.maximum(0,u-C/(1-C*B[1]));C2=choose(B2,rest,d2);det2=.5*np.sum(DQ*np.log(1-C2*B2[0]));v2=vars(C2)
 term2=0
 for i,(b,(co,vu,A),(lo,hi))in enumerate(zip(bs,datas,v2)):
  act=b>1e-25
  if not np.any(act):continue
  if np.any(lo[act]<=0):return 10.
  def ev(v):
   x=np.sqrt(v[:,None])*G2;m=np.arange(1,9)if i else np.arange(13)
   cos=np.cos(x[:,:,None]*m[None,None,:])
   power=(1-d2)*A[act]/(b[act]*v*(1-d1))
   if i:
    weights=power[:,None]*co[act];loss=np.sum(weights[:,None,:]*(1-cos),axis=2);a=np.minimum(2,.8/np.sqrt(v));ml=np.sum(weights*(np.cosh(a[:,None]*np.sqrt(v[:,None])*m)-1),axis=1);m0=np.exp(d2*a*a/2+ml)/np.sqrt(d2)
   else:
    Rv=np.sum(co[act,None,:]*cos,axis=2);power*=vu[act];loss=-power[:,None]*np.log(Rv);a=np.minimum(2,1.2/np.sqrt(v));Nloc=np.sum(co[act]*np.cosh(a[:,None]*np.sqrt(v[:,None])*m),axis=1);m0=np.exp(d2*a*a/2)*Nloc**power/np.sqrt(d2)
   val=np.sum(gw2*np.exp(-d2*G2**2/2-loss),axis=1)
   terr=2*m0/np.expm1(2*pi*a/.2)
   tail=2*.2*np.exp(-d2*24.2**2/2)/(1-np.exp(-d2*(2*24.2*.2+.2**2)/2))/np.sqrt(2*pi)
   return v*np.log(val+terr+tail)
  v=lo[act];vv=hi[act];w=np.maximum(ev(v),ev(vv))+(vv-v)**2/(16*v)
  term2+=2*np.sum(V[act]*b[act]*w)/(1-d2)
 P0=beta/(6*pi*pi)*kh*np.sum(k[:-1]**4*f[:-1])
 const=GCOUP*(-3/(5*R)-2*pi/5*n*R*R)
 result=const+mu-2*T/n*P0-T/n*(det+term1+det2+term2+c)
 return -result/GCOUP**2 if np.isfinite(result) else 10.

P=np.array([.155007252,1.357688689,.578517335,.742587199,.796342464,.126483219,.842027819,.016655864])
for g,tau in [(0.5,1),(2,1),(.75,.85),(1.5,1.15)]:
 setcase(g,tau)
 print('CASE',g,tau,'fixed prior tuple',opt(P,False),opt(P,True),flush=True)
 # single matched heldout local reopt (proposal only), no cherry-picking norm comparator
 start=P.copy()
 if tau!=1:start[0]=P[0]+(1-tau)*.4 # ideal mu temperature predictor
 best=[10.,None];cnt=0
 def fn(x):
  global cnt
  cnt+=1;y=opt(x,True)
  if y<best[0]:best[:]=[y,x.copy()]
  return y
 res=minimize(fn,start,method='Nelder-Mead',options={'maxiter':160,'xatol':2e-5,'fatol':1e-6})
 print('SELECT',g,tau,best[0],','.join(f'{x:.9f}'for x in best[1]),'matched',opt(best[1],False),'delta',opt(best[1],False)-best[0],flush=True)
