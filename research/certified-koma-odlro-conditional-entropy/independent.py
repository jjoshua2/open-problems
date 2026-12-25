from fractions import Fraction as F
from math import isqrt,factorial
D=10**30
def down(x):return F(x.numerator*D//x.denominator,D)
def up(x):return -down(-x)
def root(x):
 n=isqrt(x.numerator*D*D//x.denominator)
 return F(n,D),F(n+(F(n,D)**2<x),D)
def exp(x):
 s=sum(x**j/factorial(j)for j in range(96))
 assert 0<=x<20
 return down(s),up(s+x**96/factorial(96)/(1-x/97))
def cosh(x):
 a,b=exp(x)
 return down((a+1/b)/2),up((b+1/a)/2)
def ch(b,j):
 l,u=root(F(j));return cosh(b*l)[0],cosh(b*u)[1]
def log_raw(x):
 z=(x-1)/(x+1);assert 0<=z<=F(1,3)
 s=2*sum(z**(2*j+1)/(2*j+1)for j in range(40))
 return down(s),up(s+2*z**81/(81*(1-z*z)))
def log(x):
 k=0
 while x<1:x*=2;k-=1
 while x>2:x/=2;k+=1
 l,u=log_raw(x);a,b=log_raw(F(2))
 return (l+k*a,u+k*b) if k>=0 else (l+k*b,u+k*a)
def cond(b,q,d):
 c,s=ch(b,1),ch(b,2);a,t=ch(b,3),ch(b,4)
 vals=[(F(2),F(2)),(1+c[0],1+c[1]),(2*s[0],2*s[1]),(a[0]+t[0],a[1]+t[1])]
 lq,uq=log(q)
 L=[];U=[]
 for m,(l,u) in enumerate(vals[:d+1]):
  L.append(log(2+q*l)[0]-F(m,d)*uq);U.append(log(2+q*u)[1]-F(m,d)*lq)
 return max(L),max(U)
def star(b):
 # independent spectrum multiplicity from all odd/even spectator sets
 from math import comb
 C={}
 for m in range(7):
  mult=comb(6,m)*2**(6-m)
  C[0]=C.get(0,0)+2*mult*2**m # odd root
  for l in range(m//2+1):
   j=m-2*l;c=mult*(comb(m,l)-(comb(m,l-1)if l else 0))
   C[0]=C.get(0,0)+2*c
   for z in range(j):
    jv=(z+1)*(j-z);C[jv]=C.get(jv,0)+2*c
 assert sum(C.values())==4**7
 L=U=F(C[0])
 for k,m in C.items():
  if k:
   l,u=ch(b,k);L+=m*l;U+=m*u
 return log(L)[0]/7,log(U)[1]/7
def pair(b):
 l,u=ch(b,1)
 ql=(l-1+root((l-1)**2+16)[0])/4
 qu=(u-1+root((u-1)**2+16)[1])/4
 return log(2+2*ql)[0],log(2+2*qu)[1]
def roundup(x):return F(-(-x.numerator*10**12//x.denominator),10**12)
def rounddown(x):return -roundup(-x)
B=F(121,240);K=F(817,1000);I=F(691,1000);D0=F(108,1000)
def endpoint(t,k,A,s):
 assert 1-t*s/3>0
 A=roundup(A);E=(B-K*k-t*A/3)/(1-t*s/3)
 assert E>I*I/8 and s*B<A
 return rounddown((E-I*root(k+E/2)[1]-D0*t)/2)
for d,t,k,b,q,w in [(1,'.38','.025','1.66','1.52','.000921082360'),(1,'.29','.05','1.66','1.52','.000447724988'),(2,'.392','.025','.96','1.67','.000389074733'),(2,'.298','.05','.97','1.69','.000413460627'),(3,'.42','.025','.79','1.85','.000631997278'),(3,'.32','.05','.83','1.98','.000750497721')]:
 t,k,b,q,w=map(F,(t,k,b,q,w));p=endpoint(t,k,cond(b,q,d)[1],d*b)
 assert p==w
 print('endpoint PASS',d,t,k,p)
def nonwin(A,s,t,k,e0,x):
 h=F(1,100000);l,u=A(x);ll,lu=A(x-h);rl,ru=A(x+h)
 left=(l-lu)/h;right=(ru-l)/h
 # supporting slope of A in [left,right], affine minus s*e0*b
 y=3/(t*s)
 f=l-s*e0*x+min(0,-x*(right-s*e0),(y-x)*(left-s*e0))
 req=3*(B-K*k-e0)/t
 assert f>req and e0-I*root(k+e0/2)[0]-D0*t<0
 return float(f-req)
for t,k,e0,x,y in [('.392','.025','.3522','2.427','1.663'),('.298','.05','.3655','2.571','1.698'),('.42','.025','.3571','2.479','1.676'),('.32','.05','.3692','2.613','1.708')]:
 t,k,e0,x,y=map(F,(t,k,e0,x,y))
 print('global margins PASS',t,k,nonwin(star,F(6,7),t,k,e0,x),nonwin(pair,F(1),t,k,e0,y))
for t,k,e0,x,b,w in [('.385','.025','.35098475','1.660011','2.37','.000196677610'),('.2935','.05','.36482255','1.696287','2.286','.000095583683')]:
 t,k,e0,x,b,w=map(F,(t,k,e0,x,b,w))
 assert endpoint(t,k,star(b)[1],F(6,7)*b)==w
 print('prior calibration PASS',t,k,w,nonwin(pair,F(1),t,k,e0,x))
print('all exact independent rational endpoint and 10 global nonwin PASS')
