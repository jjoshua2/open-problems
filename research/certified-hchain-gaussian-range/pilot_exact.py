import numpy as np,math,json,itertools
from scipy.linalg import eigh
from fractions import Fraction as F
from functools import lru_cache
from ival import I,PI,phi,expneg,D,U
a0=['35.52322122','6.513143725','1.822142904','.625955266','.243076747','.100112428']
c0=['.00916359628','.04936149294','.16853830490','.37056279970','.41649152980','.13033408410']
def vec(v):return I(np.array([I.rational(x).l for x in v]),np.array([I.rational(x).h for x in v]))
a=vec(a0);c=vec(c0);A=a[:,None];B=a[None,:]
def flat(x):return I(x.l.ravel(),x.h.ravel())
P=flat(A+B);MU=flat(A*B/(A+B));FR=flat(B/(A+B));raw=2*(A*B).sqrt()/(A+B);w0=flat(c[:,None]*c[None,:]*raw*raw.sqrt());w0=w0/w0.sum()
PP=P[:,None]*P[None,:]/(P[:,None]+P[None,:])
def miderr(x):
 m=x.mid();e=U(np.maximum(m-x.l,x.h-m));return m,e
def mm(A,B):
 # interval matrix product via midpoint and standard IEEE dot-product gamma bound
 a,ae=miderr(A);b,be=miderr(B);n=a.shape[1];g=4*n*np.finfo(float).eps
 v=a@b
 # error calculations positive; conservatively inflate each matmul and sum
 e=(abs(a)@be+ae@abs(b)+ae@be+g*(abs(a)@abs(b)))*(1+4*g)+1e-250
 return I(D(v-U(e)),U(v+U(e)))
def trans(A):return I(A.l.T,A.h.T)
def trace(A):return I(np.diag(A.l),np.diag(A.h)).sum()
def spectral(A,S,nocc):
 # exact candidate X interpreted as binary64 constants then verify its congruences.
 ev,X=eigh(A.mid(),S.mid());Xi=I(X)
 B=mm(mm(trans(Xi),A),Xi);M=mm(mm(trans(Xi),S),Xi)
 residualM=M-I(np.eye(len(ev)));residualB=B-I(np.diag(ev))
 def err(R):return float(U(np.max(np.sum(np.maximum(abs(R.l),abs(R.h)),axis=1))*(1+4*len(ev)*np.finfo(float).eps)))
 es=err(residualM);eb=err(residualB)
 assert es<.1
 E=[]
 for v in ev[:nocc]:
  x=I(v)-I(eb);den=I(1)-I(es) if x.l<0 else I(1)+I(es)
  E.append((x/den).l.item())
 return I(np.array(E)).sum().l.item(),dict(es=es,eb=eb,lowest=ev[0])
def run(n,R):
 R=I.rational(R)
 @lru_cache(None)
 def pair(i,j):
  d=R*(j-i);return w0*expneg(MU*d.sq()),R*i+FR*d
 @lru_cache(None)
 def ov(k):return pair(0,k)[0].sum()
 @lru_cache(None)
 def kin(k):
  w,z=pair(0,k);return (w*(3*MU-2*MU.sq()*(R*k).sq())).sum()
 @lru_cache(None)
 def attraction(i,j,k):
  w,z=pair(i,j);return (w*phi(P,z-R*k)).sum()
 @lru_cache(None)
 def eri0(i,j,k,l):
  w1,z1=pair(i,j);w2,z2=pair(k,l)
  return (w1[:,None]*w2[None,:]*phi(PP,z1[:,None]-z2[None,:])).sum()
 def eri(i,j,k,l):
  # translation, pair swap, permutation and mirror canonicalization
  vals=[]
  for t in [(i,j,k,l),(-i,-j,-k,-l)]:
   mn=min(t);p=tuple(sorted((t[0]-mn,t[1]-mn)));q=tuple(sorted((t[2]-mn,t[3]-mn)));vals.append(tuple(sum(sorted([p,q]),())))
  return eri0(*min(vals))
 S=I(np.array([[ov(abs(i-j)).l for j in range(n)] for i in range(n)]),np.array([[ov(abs(i-j)).h for j in range(n)] for i in range(n)]))
 lo=np.empty((n,n));hi=lo.copy()
 for i in range(n):
  for j in range(n):
   z=kin(abs(i-j))
   for k in range(n):z-=attraction(i,j,k)
   lo[i,j]=z.l;hi[i,j]=z.h
 H=I(lo,hi);En=sum((I(n-k)/(R*k) for k in range(1,n)),I(0))
 # Numerically proposed inverse; rigorously bound inverse error from residual and S congruence.
 Sinv=np.linalg.inv(S.mid());Dmat=(Sinv+Sinv.T)/2
 P0=I(Dmat);Qerr=mm(P0,S)-I(np.eye(n))
 err=float(U(np.max(np.sum(np.maximum(abs(Qerr.l),abs(Qerr.h)),axis=1))*(1+4*n*np.finfo(float).eps)))
 sm=eigh(S.mid(),eigvals_only=True)[0]
 # direct spectral lower for S using S identity transform and positive eigen minimum via residual
 sm,_=spectral(S,I(np.eye(n)),1);assert sm>0
 # ||I-D S||2 bounded by sqrt(|| ||1 || ||inf); use Frobenius instead.
 qe=np.maximum(abs(Qerr.l),abs(Qerr.h));ee=float(U(U(np.sqrt(U(np.sum(qe*qe)*(1+8*n*n*np.finfo(float).eps))))/sm))
 # D+ee I >= S^-1 as a matrix; K positive map.
 K=I(np.zeros((n,n)));J=I(np.zeros((n,n)))
 kl=np.zeros((n,n));kh=kl.copy();jl=kl.copy();jh=kl.copy()
 for i in range(n):
  for j in range(n):
   kv=I(0);jv=I(0)
   for r in range(n):
    for s in range(n):
     kv+=I(U(Dmat[r,s]+ee) if r==s else Dmat[r,s])*eri(i,r,j,s)
     jv+=I(Dmat[r,s])*eri(i,j,r,s)
   kl[i,j],kh[i,j],jl[i,j],jh[i,j]=kv.l,kv.h,jv.l,jv.h
 K=I(kl,kh);J=I(jl,jh)
 const=En-(I(Dmat)*J).sum()/2
 A=H+J-K/2
 eb,ebcheck=spectral(A,S,n//2);base,basecheck=spectral(H,S,n//2)
 L=(const+2*I(eb))/n;L0=(En+2*I(base))/n
 print(n,float(R.mid()),'lower',L.l,'simple',L0.l,'inverse error',ee,'eig',ebcheck,flush=True)
 return dict(n=n,R=float(R.mid()),lower=float(L.l),baseline=float(L0.l),ee=ee,eig=ebcheck,baseline_eig=basecheck)
if __name__=='__main__':
 out=[run(n,R) for n,R in [(2,'1.4'),(2,'2.8'),(4,'1.4'),(4,'2.8')]]
 json.dump(out,open('pilot_results.json','w'),indent=2)
