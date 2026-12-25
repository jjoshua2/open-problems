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
import json
CLASS=json.loads('''{"1":{"blocks":{"(1, 0)":"-1","(1, 1)":"-12801/12800","(1, 2)":"-5000383/4000000","(2, 0)":"-559017/250000","(2, 1)":"-90662081/40000000","(2, 2)":"-50281719/20000000","(3, 0)":"-34939593/10000000","(3, 1)":"-142054449/40000000","(3, 2)":"-75636077/20000000","(4, 0)":"-9517541/2000000","(4, 1)":"-193351957/40000000","(4, 2)":"-101026851/20000000","(5, 0)":"-30133371/5000000","(5, 1)":"-244555793/40000000","(5, 2)":"-5057491/800000","(6, 0)":"-72962299/10000000","(6, 1)":"-295689797/40000000","(6, 2)":"-151860489/20000000"},"TDL":["-5000383/4000000","-50281719/40000000","-75636077/60000000","-101026851/80000000","-5057491/4000000","-50620163/40000000"],"(10, False)":["-48003689/4000000","-120753619/10000000","-242692441/20000000","-60908419/5000000","-244555793/20000000","-244555793/20000000"],"(200, False)":["-998076459/4000000","-5018270543/20000000","-629130637/2500000","-1008528161/4000000","-5049172243/20000000","-202145867/800000"],"(10, True)":["-5000383/400000","-50281719/4000000","-125955073/10000000","-252335421/20000000","-5057491/400000","-12644367/1000000"],"(32, True)":["-5000383/125000","-50281719/1250000","-806642489/20000000","-101026851/2500000","-808905369/20000000","-202396041/5000000"]},"2":{"blocks":{"(1, 0)":"-2","(1, 1)":"-25601/12800","(1, 2)":"-12801/6400","(2, 0)":"-41231057/10000000","(2, 1)":"-164927353/40000000","(2, 2)":"-82465239/20000000","(3, 0)":"-62497709/10000000","(3, 1)":"-249993961/40000000","(3, 2)":"-124998543/20000000","(4, 0)":"-83767987/10000000","(4, 1)":"-335075073/40000000","(4, 2)":"-167539099/20000000","(5, 0)":"-52519387/5000000","(5, 1)":"-420158221/40000000","(5, 2)":"-210080673/20000000","(6, 0)":"-126309643/10000000","(6, 1)":"-505241697/40000000","(6, 2)":"-252622411/20000000"},"TDL":["-12801/6400","-82465239/40000000","-41666181/20000000","-167539099/80000000","-210080673/100000000","-252622411/120000000"],"(8, True)":["-12801/800","-82465239/5000000","-13298493/800000","-167539099/10000000","-20942451/1250000","-6701753/400000"]},"1/2":{"blocks":{"(1, 0)":"-1/2","(1, 1)":"-25001917/40000000","(1, 2)":"-21252271/20000000","(2, 0)":"-1767767/1250000","(2, 1)":"-67601853/40000000","(2, 2)":"-42520779/20000000","(3, 0)":"-600803/250000","(3, 1)":"-110178441/40000000","(3, 2)":"-63791299/20000000","(4, 0)":"-17135171/5000000","(4, 1)":"-30545917/8000000","(4, 2)":"-85062133/20000000"},"TDL":["-21252271/20000000","-42520779/40000000","-63791299/60000000","-85062133/80000000"],"(8, True)":["-21252271/2500000","-42520779/5000000","-170103377/20000000","-85062133/10000000"],"(32, True)":["-21252271/625000","-42520779/1250000","-680433769/20000000","-85062133/2500000"]}}''')
def classfloors(h,N,P,k):
 return [F(x)for x in CLASS[str(h)]['TDL' if N is None else str((N,P))]][:k]
def chosen_energy(h,N,P,T):
 if N in(200,None)and not P:
  k=14;mom=moments(h,N,2*k)
  E=cert(h,N,T,k,mom,'psi')
  return E
 return direct(h,N,T,P)[0]
def solve(h,N,P,k,tol=F(1,1000)):
 floors=classfloors(h,N,P,k);floor=floors[-1]
 # safe threshold via bracket monotone E(T); failure only witness not proof separability.
 lo,hi=F(1,100),F(3,2)
 a,b=chosen_energy(h,N,P,lo);c,d=chosen_energy(h,N,P,hi)
 assert b<floor and c>=floor,(h,N,P,k,float(b),float(floor),float(c))
 for _ in range(20):
  if hi-lo<=tol:break
  x=(lo+hi)/2;a,b=chosen_energy(h,N,P,x)
  if b<floor:lo=x
  elif a>=floor:hi=x
  else:
   l=(lo+x)/2;r=(hi+x)/2;a,b=chosen_energy(h,N,P,l);c,d=chosen_energy(h,N,P,r)
   upd=False
   if b<floor:lo=l;upd=True
   if c>=floor:hi=r;upd=True
   if not upd:break
 # conservative decimal 0.0001 floor to ensure exact strict inequality and ceiling high.
 z=(lo.numerator*10000//lo.denominator);t=F(z,10000);u=F(-((-hi.numerator*10000)//hi.denominator),10000)
 El=chosen_energy(h,N,P,t);Eh=chosen_energy(h,N,P,u);assert El[1]<floor and Eh[0]>=floor
 print('DEPTH',h,N,P,k+1,'cert below',str(t),float(t),'witness crossing bracket',float(t),float(u),'floor/site',float(floor/(N or 1)),'strict margin total/site',float((floor-El[1])/(N or 1)),flush=True)
 return dict(h=str(h),N=N,periodic=P,depth_at_least=k+1,cert_T=str(t),witness_upper_T=str(u),class_floor=str(floor),E_at_T=[str(x)for x in El],E_at_upper_T=[str(x)for x in Eh])
out=[]
for h,N,P,k in [(F(1),10,False,6),(F(1),200,False,6),(F(1),10,True,6),(F(1),32,True,6),(F(1,2),8,True,4),(F(1,2),32,True,4),(F(2),8,True,6),(F(1),None,False,6),(F(1,2),None,False,4),(F(2),None,False,6)]:
 out.append(solve(h,N,P,k))
print("FINAL_JSON",json.dumps(out,separators=(',',':')))
