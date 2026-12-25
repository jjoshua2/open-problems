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
def fg_node(s,beta,kind):
 w=expi(-2*beta*s);a,b=map(F,w);tlo=(1-b)/(1+b);thi=(1-a)/(1+a)
 assert 0<=tlo<=thi<=1
 sech=lambda w:4*w/(1+w)**2
 sl,sh=sech(a),sech(b)
 if kind=='f':return (tlo/s,thi/s),((beta*s*sl-thi)/(2*s**3),(beta*s*sh-tlo)/(2*s**3))
 return (sl,sh),(-beta*sh*thi/s,-beta*sl*tlo/s)
def fg_coeff(nodes,beta,upper,kind):
 # Completely monotone: upper has 0 simple node, lower only repeated positive points.
 k=len(nodes);n=2*k+int(upper);A=[];vals=[]
 if upper:
  A.append([F(1)]+[F(0)]*(n-1));v=beta if kind=='f'else F(1);vals.append((v,v))
 for s in nodes:
  x=s*s;v,der=fg_node(s,beta,kind)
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
  D=10**70;v=(hi if upper else lo)*D;p.append(F(-((-v.numerator)//v.denominator)if upper else v.numerator//v.denominator,D))
 return p
def qmom(N,i,K):
 assert 0<=i<N-1
 # local B=hI-shift, h=1, u=e_{i+1},v=B e_i=e_i-e_{i+1}
 U=[0]*N;V=[0]*N;U[i+1]=1;V[i]=1;V[i+1]=-1
 out=[]
 for vec in ([u+v for u,v in zip(U,V)],[u-v for u,v in zip(U,V)]):
  z=vec[:];m=[sum(a*b for a,b in zip(vec,z))]
  for j in range(1,K+1):
   y=[(1 if t==0 else 2)*z[t]-(z[t-1]if t else 0)-(z[t+1]if t+1<N else 0)for t in range(N)]
   z=y;m.append(sum(a*b for a,b in zip(vec,z)))
  out.append(m)
 return out
def local(T,k,mom,kind):
 beta=1/T
 lo=fg_coeff(nodes(F(1),k,False),beta,False,kind);hi=fg_coeff(nodes(F(1),k,True),beta,True,kind)
 # positive quadratic forms of u+v, u-v; M spectrum nonnegative.
 a,b=mom
 al=sum(x*y for x,y in zip(lo,a));ah=sum(x*y for x,y in zip(hi,a));bl=sum(x*y for x,y in zip(lo,b));bh=sum(x*y for x,y in zip(hi,b))
 assert al<=ah and bl<=bh
 return ((bl-ah)/4,(bh-al)/4),((al,ah),(bl,bh))
for N,i in [(10,0),(10,4),(200,0),(200,99)]:
 for T in map(F,('0.1','0.2','0.3','0.4','0.5','0.8','1')):
  mom=qmom(N,i,28)
  C,_=local(T,14,mom,'f');D,_=local(T,14,mom,'g')
  print(N,i+1,T,'P',tuple(float((1+x)/2)for x in C),'D',tuple(map(float,D)),flush=True)
