from fractions import Fraction as F
from math import comb,isqrt,factorial
import sympy as sp,json
from itertools import product
from functools import lru_cache
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),64);c,d=at(F(1,239),36);pl,ph=16*a-4*d,16*b-4*c
def up(x,S=10**15):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**15):return F(x.numerator*S//x.denominator,S)
def sq(x,S=10**30):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
def cb(x,S=10**30):
 l,h=0,1
 while F(h,S)**3<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,S)**3<=x:l=m
  else:h=m
 return F(l,S),F(h,S)
def pm(a,b):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
def power(a,n):
 o=[F(1)]
 for i in range(n):o=pm(o,a)
 return o

x=sp.Symbol('x')
def S(x):return sp.Rational(x.numerator,x.denominator)
def pp(p):return sp.Poly(sum(S(c)*x**j for j,c in enumerate(p)),x,domain='QQ')
def evalp(P,x):return sum(c*x**j for j,c in enumerate(P))
def pos_interval(p,l,u,known=()):
 z=pp(p);assert l<=u
 if z.is_zero:return
 # endpoints factored with signs so positive on interval
 for t in (l,u):
  while z.eval(S(t))==0:
   f=sp.Poly(x-S(t) if t==l else S(t)-x,x,domain='QQ');z=z.exquo(f)
 for t in known:
  if l<t<u:
   while z.eval(S(t))==0:
    # interior only even multiplicity allowed
    f=sp.Poly((x-S(t))**2,x,domain='QQ');z=z.exquo(f)
 assert z.count_roots(S(l),S(u))==0 and z.eval(S((l+u)/2))>0
 assert evalp(p,l)>=0 and evalp(p,u)>=0

h=F(1,8)
OLD=["-.987","-.902","-.753","-.582","-.191",".101",".62394","1.1422","1.871","2.245"]
NEW=["-.989611","-.901544","-.749742","-.6","-.209",".083141",".615353","1.128063","1.848246","2.216781"]
def build(params,free,scale):
 A=list(map(F,params[:7]));contacts=[F(v)/h for v in params[7:]]
 J=20+len(free);free=list(map(F,free))
 B=[F(1)]
 for a in A:B=pm(B,[a*a,-2*a,F(1)])
 def laur(P):
  b={j:F(0)for j in range(-J,J+1)}
  for k,c in enumerate(P):
   for l in range(k+1):b[k-2*l]+=c*F(comb(k,l),2**k)
  assert all(b[j]==b[-j]for j in range(J+1))
  return b
 def hv(b,s,order=0):
  fac=[F(1,720),F(-1,120),F(1,24)][order]
  return fac*sum(v*((-1)**k)*comb(6,k)*max(F(0),j+3-k-s)**(6-order)for j,v in b.items()for k in range(7))
 cols=[pm(B,power([F(1),F(-1)],j))for j in range(7+len(free))]
 lc=[laur(p)for p in cols]
 M=[[evalp(p,F(1))for p in cols]]+[[hv(b,s,o)for b in lc]for s in contacts for o in (0,1)]
 mat=sp.Matrix([[S(x)for x in row]for row in M]);rhs=sp.Matrix([1,0,0,0,0,0,0])
 if free:rhs-=mat[:,7:]*sp.Matrix(list(map(S,free)))
 q=[F(x)for x in mat[:,:7].inv()*rhs]+free
 assert mat*sp.Matrix(list(map(S,q)))==sp.Matrix([1,0,0,0,0,0,0])
 P=[sum(q[j]*cols[j][i]for j in range(len(q))if i<len(cols[j]))for i in range(J+1)];b=laur(P)
 assert evalp(P,F(1))==1 and sum(b.values())==1 and all(hv(b,s)==hv(b,s,1)==0 for s in contacts)
 # Fourier needs Q>=0 only on u=1-cos(t) in [0,2].
 pos_interval(q,F(0),F(2))
 def hp(n):
  P=[F(0)]*7
  for j,v in b.items():
   for k in range(7):
    t=j+3-k
    if t<=n:continue
    for i in range(7):P[i]+=v*F((-1)**(k+i)*comb(6,k)*comb(6,i)*t**(6-i),720)
  return P
 pieces=[]
 for n in range(J+3):
  p=hp(n);assert evalp(p,F(n))==hv(b,F(n))and evalp(p,F(n+1))==hv(b,F(n+1))
  pos_interval(p,F(n),F(n+1),contacts);pieces.append(p)
 assert hv(b,F(0))==F(1,2) and hv(b,F(J+3))==0
 for n,p in enumerate(pieces):
  u=min(F(n+1),contacts[0])
  if u>n:
   dp=[-i*p[i]for i in range(1,len(p))]
   pos_interval(dp,F(n),u)
 # U(r)=2H(s)/r; r^3 U''/2 = s^2 H''-2s H'+2H, coefficient (i-1)(i-2).
 for n,p in enumerate(pieces):
  u=min(F(n+1),contacts[0])
  if u>n:pos_interval([v*(i-1)*(i-2)for i,v in enumerate(p)],F(n),u,contacts)
 print('truncated U convex exact PASS',flush=True)
 g0=(66*b[0]+52*b[1]+2*b[2])/(120*h)
 m2=h*h*(F(1,2)+2*sum(j*j*b[j]for j in range(1,J+1)))
 assert g0>0 and m2>0
 rho=F(scale); C=g0/rho+F(3,4)*rho*rho*m2
 C0=F(895929255149,10**12)
 def cap(z,rr):
  s=z/(rr*h);assert s<contacts[0]
  U=low(2*hv(b,s)/z,10**14);assert U>0
  C=g0/rr+F(3,4)*rr*rr*m2
  return up(2*(C-C0)/U,10**12)
 print('PASS',params,free,'C',str(up(C)),float(C),'g0,m2',float(g0),float(m2),'support',J+3,flush=True)
 def inv(rr):
  C=g0/rr+F(3,4)*rr*rr*m2;slack=2*(C-C0);assert slack>0
  l=0;u=int(rr*h*contacts[0]*10**9)
  while u-l>1:
   k=(l+u)//2;r=F(k,10**9);U=2*hv(b,r/(rr*h))/r
   if U>=slack:l=k
   else:u=k
  return F(l,10**9),F(u,10**9)
 return (g0,m2,C,cap,inv)

for name,params,free in [('base',OLD,[]),('new',NEW,[]),('LP3half',OLD,['-1.078496','.509093','-.309343'])]:
 try:
  g,m,c,cap,inv=build(params,free,'1.61199')
  # selected scale maximizes inverse on a fixed rational grid; exact.
  best=max((inv(F(j,1000))[0],F(j,1000))for j in range(1580,1681))
  print(name,'best exact nearest mean lower',str(best[0]),float(best[0]),'rho',str(best[1]),flush=True)
 except Exception as e:print(name,'FAIL',type(e).__name__,str(e))
