from fractions import Fraction as F
from math import factorial,isqrt
# pi lower from Machin 16 atan(1/5)-4 atan(1/239) alternating series
def atan_interval(q,n):
 s=sum(((-1)**k*F(1,q**(2*k+1)*(2*k+1)) for k in range(n)),F(0));t=F(1,q**(2*n+1)*(2*n+1))
 return (s,s+t) if n%2==0 else (s-t,s)
a,b=atan_interval(5,20);c,d=atan_interval(239,6);pl=16*a-4*d
P=F(3141592653589793,10**15);assert P<pl
S=10**12;D=10**12
def upper(N):
 ss=[]
 for i in range(N):
  x=P*i/(2*N)
  t=sum(((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(6)),F(0))
  assert t>=0
  ss.append(t.numerator*S//t.denominator)
 assert ss[0]==0 and min(ss[1:])>0
 total=0
 for a in ss:
  for b in ss:
   if a==b==0:continue
   lo=isqrt(a*a+b*b);assert lo>0
   total+=(S*D+2*lo-1)//(2*lo)
 # first square integral ≤1/N using asinh(1)<1 (integral over rectangle, no trig)
 return F(total,D*N*N)+F(1,N)
for N in [1024,2048]:
 q=upper(N);print(N,str(q),float(q),float(1/(q*q)))

I=upper(2048)
def sqrtupper(v,S=10**12):
 t=(v.numerator*S*S+v.denominator-1)//v.denominator
 z=isqrt(t);z+=z*z<t
 return F(z,S)
for h in [F(1,2),F(1),F(2),F(12,5),F(5,2),F(61,20),F(152219,50000)]:
 L=1-sqrtupper(h)*I
 print('h',str(h),'m2_lower',str(L),float(L))
