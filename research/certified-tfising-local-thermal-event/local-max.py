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
 xlo=dyad(r*PILO,Clo);xhi=dyad(r*PIHI,Chi)
 alo=Clo.multiply(xlo,xlo);ahi=Chi.multiply(xhi,xhi)
 tlo=thi=O;lo=hi=O
 for k in range(1,31):
  d=Dec((2*k-1)*(2*k))
  tlo=Clo.divide(Clo.multiply(tlo,alo),d);thi=Chi.divide(Chi.multiply(thi,ahi),d)
  if k%2:lo=Clo.subtract(lo,thi);hi=Chi.subtract(hi,tlo)
  else:lo=Clo.add(lo,tlo);hi=Chi.add(hi,thi)
 # k=31 first omitted negative, tail alternating decreasing for angle<=pi.
 tail=Chi.divide(Chi.multiply(thi,ahi),Dec(61*62))
 lo=Clo.subtract(lo,tail)
 Q=10**42
 a=F(lo)*Q;b=F(hi)*Q
 return max(F(-1),F(a.numerator//a.denominator,Q)),min(F(1),F(-((-b.numerator)//b.denominator),Q))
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
def mul_signed(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def sumI(A):
 a=b=F(0)
 for x,y in A:a+=x;b+=y
 return a,b
def roundI(a,Q=10**28):
 return F((a[0]*Q).numerator//(a[0]*Q).denominator,Q),F(-((-(a[1]*Q).numerator)//(a[1]*Q).denominator),Q)
@lru_cache(maxsize=None)
def local_weights(N,i):
 # h=1 only. eigenvector u_j(m)=sqrt(4/(2N+1)) cos[(m+.5)theta_j], theta_j=pi*(2j+1)/(2N+1).
 out=[]
 for j in range(N):
  theta=F(2*j+1,2*N+1)
  a=roundI(cospi(F(2*i+1,2)*theta));b=roundI(cospi(F(2*i+3,2)*theta))
  w=mul_signed(b,minus(b,a));w=(F(4,2*N+1)*w[0],F(4,2*N+1)*w[1]);out.append(w)
 assert sumI(out)[0]<=1<=sumI(out)[1]
 return tuple(out)
@lru_cache(maxsize=None)
def fg_direct(slo,shi,T,kind):
 beta=1/T
 # f and g decreasing in s for s>0.
 vals=[]
 for s in (shi,slo):
  w=expi(-2*beta*s);a,b=map(F,w)
  if kind=='g':sec=lambda x:4*x/(1+x)**2;vals.append((sec(a),sec(b)))
  else:vals.append(((1-b)/(1+b)/s,(1-a)/(1+a)/s))
 return roundI((vals[0][0],vals[1][1]),10**40)
def local_at(N,i,T,kind):
 s=spectrum(F(1),N,None);w=local_weights(N,i)
 return sumI(mul_signed(a,fg_direct(*b,T,kind))for a,b in zip(w,s))
def uniformD(N,i,Tlo,Thi):
 s=spectrum(F(1),N,None);w=local_weights(N,i)
 # g(T,s) increases in T and decreases in s; all T range.
 return sumI(mul_signed(a,(fg_direct(*b,Tlo,'g')[0],fg_direct(*b,Thi,'g')[1]))for a,b in zip(w,s))
def cert_interval(N,i,a,b,sgn,level=0):
 q=uniformD(N,i,a,b)
 if (sgn>0 and q[0]>0)or(sgn<0 and q[1]<0):return [(a,b,q)]
 assert level<17,(N,i,a,b,q)
 m=(a+b)/2
 return cert_interval(N,i,a,m,sgn,level+1)+cert_interval(N,i,m,b,sgn,level+1)
def divI(a,b):
 assert b[0]>0;return mul_signed(a,(1/b[1],1/b[0]))
def cond(N,i,T):
 C=local_at(N,i,T,'f');D=local_at(N,i,T,'g');p=((C[0]+1)/2,(C[1]+1)/2);assert 0<p[0]<=p[1]<1
 E,_=direct(F(1),N,T,False)
 a=minus(E,divI(D,(2*p[0],2*p[1])))
 b=sumI([E,divI(D,(2*(1-p[1]),2*(1-p[0])))])
 return p,D,a,b
import json
def tanh_bound(s,T):
 a,b=map(F,expi(-2*s/T));return (1-b)/(1+b),(1-a)/(1+a)
def uniformDprime(N,i,Tlo,Thi):
 S=spectrum(F(1),N,None);W=local_weights(N,i);out=[]
 for w,(slo,shi)in zip(W,S):
  # d/dT g(s,T)=2s/T² sech²(s/T) tanh(s/T), all factors positive.
  gl=fg_direct(slo,shi,Tlo,'g')[0];gh=fg_direct(slo,shi,Thi,'g')[1]
  tl=tanh_bound(slo,Thi)[0];th=tanh_bound(shi,Tlo)[1]
  z=roundI((2*slo/Thi**2*gl*tl,2*shi/Tlo**2*gh*th),10**40)
  out.append(mul_signed(w,z))
 return sumI(out)
def coverprime(N,i,a,b,lev=0):
 q=uniformDprime(N,i,a,b)
 if q[0]>0:return [(a,b,q)]
 assert lev<15,(N,i,a,b,q)
 m=(a+b)/2;return coverprime(N,i,a,m,lev+1)+coverprime(N,i,m,b,lev+1)
import json
out=[]
for N,i,l,h in [(200,0,F(3,5),F(4,5)),(10,0,F(3,5),F(4,5)),(10,4,F(3,10),F(2,5))]:
 a=local_at(N,i,l,'g');b=local_at(N,i,h,'g')
 assert a[1]<0<b[0]
 Q=coverprime(N,i,l,h);assert Q[0][0]==l and Q[-1][1]==h and all(Q[j][1]==Q[j+1][0]for j in range(len(Q)-1))
 dlo=min(z[0]for a,b,z in Q)
 lo=l;hi=h
 for _ in range(14):
  m=(lo+hi)/2;v=local_at(N,i,m,'g')
  if v[1]<0:lo=m
  elif v[0]>0:hi=m
  else:break
 assert local_at(N,i,lo,'g')[1]<0<local_at(N,i,hi,'g')[0]
 print("unique local maximum",N,i+1,"T",float(lo),float(hi),"dD/dT lower",float(dlo),"cover",len(Q),flush=True)
 out.append(dict(N=N,bond=i+1,interval=[str(l),str(h)],maximum_bracket=[str(lo),str(hi)],D_at_bracket=[list(map(str,local_at(N,i,lo,'g'))),list(map(str,local_at(N,i,hi,'g')))],Dprime_cover=[dict(T=[str(a),str(b)],Dprime=list(map(str,q)))for a,b,q in Q]))
print("FINAL_JSON",json.dumps(out,separators=(',',':')))
