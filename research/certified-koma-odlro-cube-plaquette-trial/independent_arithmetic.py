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
for r,t,k,b,q,w in [(2,'.43','.025','.79','1.85','.000721312524'),(2,'.33','.05','.83','1.98','.000851337607'),(3,'.44','.025','.80','1.88','.000922386405'),(3,'.34','.05','.83','1.98','.001050547604')]:
 t,k,b,q,w=map(F,(t,k,b,q,w))
 B=-F(['0','0','-1.525428668','-1.538909406'][r])/3
 p=endpoint(t,k,cond(b,q,3)[1],3*b)
 assert p==w
 print('new endpoint PASS',r,t,k,p)
B=F(121,240)
def minor(b):
 a,c=ch(b,3);d,e=ch(b,4)
 l=a+d;u=c+e
 ql=(l-2+root((l-2)**2+16)[0])/4
 qu=(u-2+root((u-2)**2+16)[1])/4
 return log(2+2*ql)[0],log(2+2*qu)[1]
def nonwin(A,s,t,k,e0,x):
 h=F(1,100000);l,u=A(x);ll,lu=A(x-h);rl,ru=A(x+h)
 left=(l-lu)/h;right=(ru-l)/h
 # supporting slope of A in [left,right], affine minus s*e0*b
 y=3/(t*s)
 f=l-s*e0*x+min(0,-x*(right-s*e0),(y-x)*(left-s*e0))
 req=3*(B-K*k-e0)/t
 assert f>req and e0-I*root(k+e0/2)[0]-D0*t<0
 return float(f-req)
for t,k,e0,x in [('.43','.025','.3588734','.7972'),('.33','.05','.3709547','.8166'),('.44','.025','.36062','.8'),('.34','.05','.3726309','.8193')]:
 t,k,e0,x=map(F,(t,k,e0,x))
 print('global dimer nonwin PASS',t,k,nonwin(minor,F(3),t,k,e0,x))
