import numpy as np
from fractions import Fraction as F
from itertools import product
from math import sin,cos,pi,isqrt
from decimal import Decimal as Dec,Context,ROUND_FLOOR,ROUND_CEILING,InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal
from functools import lru_cache
import json
Clo=Context(prec=100,rounding=ROUND_FLOOR,Emin=-999999,Emax=999999)
Chi=Context(prec=100,rounding=ROUND_CEILING,Emin=-999999,Emax=999999)
for C in (Clo,Chi):
 for t in (InvalidOperation,DivisionByZero,Overflow,Underflow,Subnormal):C.traps[t]=True
Z=Dec(0);O=Dec(1)
def dyad(x,C):
 x=F(x);return C.divide(Dec(x.numerator),Dec(x.denominator))
def add(x,y):return Clo.add(x[0],y[0]),Chi.add(x[1],y[1])
def mul(x,y):
 assert x[0]>=0 and y[0]>=0
 return Clo.multiply(x[0],y[0]),Chi.multiply(x[1],y[1])
@lru_cache(maxsize=None)
def expi(x):
 # exact rational scaling and positive Taylor, no Decimal elementary transcendental.
 x=F(x);neg=x<0;x=abs(x);r=0
 while x>F(1,8):x/=2;r+=1
 ylo=dyad(x,Clo);yhi=dyad(x,Chi)
 def series(y,C,upper):
  a=s=O
  for k in range(1,33):
   a=C.divide(C.multiply(a,y),Dec(k));s=C.add(s,a)
  if upper:s=C.add(s,C.multiply(Dec(2),C.divide(C.multiply(a,y),Dec(33))))
  for _ in range(r):s=C.multiply(s,s)
  return s
 a,b=series(ylo,Clo,False),series(yhi,Chi,True)
 return (Clo.divide(O,b),Chi.divide(O,a))if neg else(a,b)
def ln_small(x):
 # exact x in [1,2], z∈[0,1/3], ln=2*atanh z. Tail < 2 * first missing term; use 3×last/next on upper.
 assert F(1)<=x<=F(2);z=(x-1)/(x+1)
 def series(C,up):
  y=dyad(z,C);w=C.multiply(y,y);a=y;s=Z
  for m in range(80):
   s=C.add(s,C.divide(a,Dec(2*m+1)));a=C.multiply(a,w)
  if up:s=C.add(s,C.multiply(Dec(2),C.divide(a,Dec(161))))
  return C.multiply(Dec(2),s)
 return series(Clo,False),series(Chi,True)
L2=ln_small(F(2))
def lni(x):
 x=F(x);assert x>0;k=0
 while x>=2:x/=2;k+=1
 while x<1:x*=2;k-=1
 a,b=ln_small(x)
 if k>=0:return Clo.add(a,Clo.multiply(Dec(k),L2[0])),Chi.add(b,Chi.multiply(Dec(k),L2[1]))
 return Clo.add(a,Clo.multiply(Dec(k),L2[1])),Chi.add(b,Chi.multiply(Dec(k),L2[0]))

def psival(s,beta):
 w=expi(-2*beta*s);a,b=map(F,w)
 tlo=(1-b)/(1+b);thi=(1-a)/(1+a)
 assert 0<=tlo<=thi<=1
 vlo,vhi=s*tlo,s*thi
 # w=e^-2βs lies in (0,1]; sech² increasing on [0,1].
 sec=lambda w:F(4)*w/(1+w)**2
 return (vlo,vhi),(tlo/(2*s)+beta*sec(a)/2,thi/(2*s)+beta*sec(b)/2)
def phival(s,beta):
 w=expi(-2*beta*s);f=(F(beta*s)+F(lni(Clo.add(O,w[0]))[0]),F(beta*s)+F(lni(Chi.add(O,w[1]))[1]))
 a,b=map(F,w)
 return f,(beta/(2*s)*(1-b)/(1+b),beta/(2*s)*(1-a)/(1+a))
def coeffs(nodes,beta,lower,kind):
 k=len(nodes);n=2*k+int(lower);A=[];vals=[]
 if lower:A.append([F(1)]+[F(0)]*(n-1));vals.append((F(0),F(0))if kind=='psi'else tuple(map(F,L2)))
 for s in nodes:
  x=s*s;v,der=(psival(s,beta)if kind=='psi'else phival(s,beta))
  A.append([x**j for j in range(n)]);vals.append(v)
  A.append([F(0)]+[j*x**(j-1)for j in range(1,n)]);vals.append(der)
 A=[row+[F(i==j)for j in range(n)]for i,row in enumerate(A)]
 for j in range(n):
  i=next(i for i in range(j,n)if A[i][j]);A[i],A[j]=A[j],A[i];q=A[j][j];A[j]=[x/q for x in A[j]]
  for i in range(n):
   if i!=j:
    q=A[i][j]
    if q:A[i]=[x-q*y for x,y in zip(A[i],A[j])]
 assert all(A[i][:n]==[F(i==j)for j in range(n)]for i in range(n))
 p=[]
 for j in range(n):
  lo=sum(q*(vals[i][0]if q>=0 else vals[i][1])for i,q in enumerate(A[j][n:]));hi=sum(q*(vals[i][1]if q>=0 else vals[i][0])for i,q in enumerate(A[j][n:]))
  assert lo<=hi
  D=10**70;v=(lo if lower else hi)*D
  p.append(F(v.numerator//v.denominator if lower else -((-v.numerator)//v.denominator),D))
 return p
def nodes(h,k,lower):
 # float proposes rational s, proof at any distinct positive nodes.
 h=float(h)
 angles=[2*pi*j/(2*k+1)for j in range(1,k+1)]if lower else[(2*j-1)*pi/(2*k)for j in range(1,k+1)]
 return [F(round(1e6*(h*h+1-2*h*cos(t))**.5),10**6)for t in angles]
def moments(h,N,K):
 # O chain B=h I - shift_lower (matrix sign irrelevant), rational scale h=p/q.
 h=F(h);p,q=h.numerator,h.denominator
 if N is None:
  # TDL moment constant Laurent coefficient of h²+1−h(z+z^-1); no boundary extrapolation assumption.
  d={0:1};out=[F(1)]
  for j in range(1,K+1):
   z={}
   for a,b in d.items():
    for c,v in ((0,p*p+q*q),(-1,-p*q),(1,-p*q)):z[a+c]=z.get(a+c,0)+v*b
   d=z;out.append(F(d[0],q**(2*j)))
  return out
 # exact integer tridiagonal multiplication, restrict bands by inclusion in each power
 diag=[p*p]+[p*p+q*q]*(N-1);off=-p*q
 A=np.eye(N,dtype=object);out=[F(N)]
 for j in range(1,K+1):
  # A'=(B B^T) A rowwise, exact
  C=np.empty_like(A)
  for i in range(N):
   C[i]=diag[i]*A[i]
   if i>0:C[i]+=off*A[i-1]
   if i+1<N:C[i]+=off*A[i+1]
  A=C;out.append(F(sum(int(A[i,i])for i in range(N)),q**(2*j)))
 return out
def cert(h,N,T,k,mom,kind):
 beta=1/T;lo=coeffs(nodes(h,k,True),beta,True,kind);hi=coeffs(nodes(h,k,False),beta,False,kind)
 a=sum(x*y for x,y in zip(lo,mom));b=sum(x*y for x,y in zip(hi,mom));assert a<=b
 return -b,-a
from functools import lru_cache
def atan_interval(q,n=40):
 a=sum((F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(n)),F(0))
 term=F((-1)**n,(2*n+1)*q**(2*n+1))
 return min(a,a+term),max(a,a+term)
p0,p1=atan_interval(5);q0,q1=atan_interval(239);PILO=16*p0-4*q1;PIHI=16*p1-4*q0
@lru_cache(maxsize=None)
def cospi(r):
 r=F(r)%2
 if r>1:r=2-r
 if r==0:return F(1),F(1)
 if r==1:return F(-1),F(-1)
 if r==F(1,2):return F(0),F(0)
 a,b=r*PILO,r*PIHI;x=(a+b)/2;rad=(b-a)/2
 # alternating tail terms decreasing beyond k=30; bound sign.
 term=F(1);s=term
 for k in range(1,31):term=-term*x*x/((2*k-1)*(2*k));s+=term
 tail=-term*x*x/(61*62)
 return max(F(-1),min(s,s+tail)-rad),min(F(1),max(s,s+tail)+rad)
def sqrt_interval(lo,hi):
 assert 0<=lo<=hi;D=10**18
 a=isqrt((lo.numerator*D**2)//lo.denominator);b=isqrt((hi.numerator*D**2)//hi.denominator)+1
 return F(a,D),F(b,D)
@lru_cache(maxsize=None)
def spectrum(h,N,P):
 if P is None:
  assert h==1
  angles=[F(2*j+1,2*N+1)for j in range(N)]
 else:
  angles=[F(2*j+(1 if P==1 else 0),N)for j in range(N)]
 intervals=[]
 for r in angles:
  a,b=cospi(r);lo=max(F(0),h*h+1-2*h*b);hi=h*h+1-2*h*a
  if r==0 or r==1:intervals.append((abs(h-1),abs(h-1))if r==0 else(h+1,h+1))
  else:intervals.append(sqrt_interval(lo,hi))
 return tuple(intervals)
def add(x,y):return Clo.add(x[0],y[0]),Chi.add(x[1],y[1])
def mul(x,y):
 assert x[0]>=0 and y[0]>=0
 return Clo.multiply(x[0],y[0]),Chi.multiply(x[1],y[1])
def parity_mom(q,beta):
 e=(O,O);o=(Z,Z);me=(Z,Z);mo=(Z,Z)
 for a in q:
  w=expi(-2*beta*a);c=(dyad(2*a,Clo),dyad(2*a,Chi))
  en=add(e,mul(o,w));on=add(o,mul(e,w))
  men=add(me,mul(add(mo,mul(o,c)),w));mon=add(mo,mul(add(me,mul(e,c)),w))
  e,o,me,mo=en,on,men,mon
 return e,o,me,mo
def direct(h,N,T,periodic):
 beta=1/T;R=F(N)*(h+1)+1;Ztot=(Z,Z);Mtot=(Z,Z)
 for P in ([1,-1]if periodic else[None]):
  spec=spectrum(h,N,P);q=[(a+b)/2 for a,b in spec];eps=sum((b-a)/2 for a,b in spec)
  e,o,me,mo=parity_mom(q,beta)
  if P is None:Q=add(e,o);M=add(me,mo)
  else:
   # original B=-hI + shift, wrap -P; even N, det original h^N+P
   assert N%2==0
   det=h**N+P
   eta=P*((det>0)-(det<0))if det else 1
   Q,M=(e,me)if eta==1 else(o,mo)
  shift=R-sum(q);assert shift>eps
  weight=(expi(-beta*(shift+eps))[0],expi(-beta*(shift-eps))[1])
  W=mul(Q,weight)
  Wm=mul(add(M,mul(Q,(dyad(shift-eps,Clo),dyad(shift+eps,Chi)))),weight)
  Ztot=add(Ztot,W);Mtot=add(Mtot,Wm)
 # Ztot=e^-βR Zspin, energy moment shifted +R.
 Er=(Clo.subtract(Clo.divide(Mtot[0],Ztot[1]),dyad(R,Chi)),Chi.subtract(Chi.divide(Mtot[1],Ztot[0]),dyad(R,Clo)))
 Fr=(dyad(-R-T*F(lni(Ztot[1])[1]),Clo),dyad(-R-T*F(lni(Ztot[0])[0]),Chi))
 return tuple(map(F,Er)),tuple(map(F,Fr))
import sympy as sp
def spin_h(N,h,Pbc,P=None):
 h=F(h);scale=h.denominator
 dim=1<<N;A=[[0]*dim for _ in range(dim)]
 for s in range(dim):
  z=[1-2*(s>>i&1)for i in range(N)]
  A[s][s]=-scale*(sum(z[i]*z[i+1]for i in range(N-1))+(z[-1]*z[0]if Pbc else 0))
  for i in range(N):A[s][s^(1<<i)]-=h.numerator
 if P is None:return A,scale
 # orthonormal |s>+P|complement s> /sqrt2, exact integer sector entries
 full=dim-1;rep=[s for s in range(dim)if s<(s^full)]
 B=[[A[a][b]+P*A[a][b^full]for b in rep]for a in rep]
 return B,scale
def spin_roots(A,scale):
 M=sp.Matrix(A);p=sp.Poly(M.charpoly().as_expr())
 intervals=sp.polys.polytools.intervals(p,eps=sp.Rational(1,10**20));out=[]
 for (a,b),m in intervals:out.extend([(F(a)/scale,F(b)/scale)]*m)
 return sorted(out)
def jw_roots(N,h,P):
 s=spectrum(h,N,P);det=h**N+P if P is not None else None
 eta=P*((det>0)-(det<0))if det else 1
 out=[]
 for bits in product((-1,1),repeat=N):
  # p'_j=-1 unexcited, +1 excited
  if P is not None and (-1)**sum(b>0 for b in bits)!=eta:continue
  lo=sum(a if b>0 else -c for (a,c),b in zip(s,bits));hi=sum(c if b>0 else -a for(a,c),b in zip(s,bits))
  out.append((lo,hi))
 return sorted(out,key=lambda v:sum(v))
for h,N,Pbc in [(F(1),4,False),(F(1),4,True),(F(1,2),4,True),(F(2),4,True)]:
 for P in ([1,-1]if Pbc else[None]):
  A,q=spin_h(N,h,Pbc,P);roots=spin_roots(A,q);J=jw_roots(N,h,P)
  assert len(roots)==len(J)
  assert all(a<=d and c<=b for(a,b),(c,d)in zip(roots,J))
  print("exact small spin charpoly vs JW",h,N,P,len(J),"all overlap",flush=True)
