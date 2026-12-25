from fractions import Fraction as F
from math import comb,factorial,isqrt
import sympy as sp,json
DATA=[["d3_M6",[56384143,-5488943,4651907,-33810467,7676197,-1232229,1012733],[50000000,50000000,50000000,100000000,20000000,6250000,25000000]],["d3_M16",[8401563,14436413,93899,-66647,310577,-9853593,384233,-21114309,45394667,-179134391,63312849,-23105211,104779189,-86925323,48820267,-3282083,124033],[10000000,100000000,2000000,4000000,20000000,100000000,2000000,50000000,50000000,100000000,20000000,5000000,20000000,20000000,20000000,4000000,1000000]]]
def at(x,n):
 a=sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=at(F(1,5),64);c,d=at(F(1,239),36);pl,ph=16*a-4*d,16*b-4*c
def sq(x,S=10**45):
 l=isqrt(x.numerator*S*S//x.denominator);return F(l,S),F(l if F(l*l,S*S)==x else l+1,S)
def up(x,S=10**15):return F(-((-x.numerator*S)//x.denominator),S)
def low(x,S=10**15):return F(x.numerator*S//x.denominator,S)
slo,shi=sq(pl)[0],sq(ph)[1];cl,ch=1/shi,1/slo
def hor(H,a,b):
 l=h=F(0)
 for c in H[::-1]:
  V=[l*a,l*b,h*a,h*b];l,h=min(V)+c,max(V)+c
 return l,h
# Exact continued fraction for F(y)= exp(y) erfc(sqrt y)/sqrt y.
# s_n= I_n/(sqrt(y)I_{n−1}), I_n=∫t^n exp(−t²−2sqrt(y)t)dt, s_n=n/[2y(1+s_{n+1})].
# Tail s_M in [0,M/(2y)], propagate interval rational with outward 10^-45 to bound exact.
def mills(y,M):
 assert y>0
 l,h=F(0),F(M,1)/(2*y)
 for n in range(M-1,0,-1):
  l,h=low(F(n,1)/(2*y*(1+h)),10**45),up(F(n,1)/(2*y*(1+l)),10**45)
 return cl/(y*(1+h)),ch/(y*(1+l))

def polys(c):
 M=len(c)-1;P=[F(0)]*(M+1);poch=F(1)
 for k in range(M+1):
  if k:poch*=F(2*k-1,2)
  P[k]=sum(c[m]*(-1)**k*comb(m,k)for m in range(k,M+1))/poch
 R=[];H=[];poch=F(1)
 for k in range(M+1):
  if k:poch*=F(2*k-1,2)
  R.append(c[k]/poch)
  if k<M:H.append(sum(c[k+1:])/(poch*F(2*k+1,2)))
 return P,R,H
def poly(P):
 x=sp.Symbol('x');return sp.Poly(sum(sp.Rational(v.numerator,v.denominator)*x**i for i,v in enumerate(P)),x)
out=[]
for name,nu,nd in DATA:
 c=[F(a,b)for a,b in zip(nu,nd)];assert sum(c)==1 and c[-1]>0 and c[0]>0
 P,R,H=polys(c);p=poly(P);assert P[0]>0 and P[-1]>0 and p.count_roots(0,None)==0
 dP=p.diff();iroots=[(F(a),F(b))for (a,b),m in dP.intervals(inf=0,eps=sp.Rational(1,10**30))];assert len(iroots)==dP.count_roots(0,None)
 pmin=min([P[0]]+[hor(P,a,b)[0]for a,b in iroots]);assert pmin>0
 # Q=erfc sqrt(s)+ exp(-s) sqrt(s)/sqrt(pi)*H(s); Q' = -exp(-s)/sqrt(pi*s)*R(s).
 assert all(F(2*k+1,2)*H[k]-(H[k-1]if k else 1)==-R[k] for k in range(len(H)))
 assert H[-1]==R[-1]>0
 rr=poly(R);br=rr.intervals(inf=0,eps=sp.Rational(1,10**30));assert rr.count_roots(0,None)==len(br)
 roots=[]
 for (a,b),m in br:
  a,b=F(a),F(b);assert a>0 and m==1
  hmin,hmax=hor(H,a,b)
  # Remove π factor by using continued fraction directly: F_scaled= sqrtπ e^s erfc(sqrt s)/sqrt s = 1/(s(1+s1)).
  M=32;l,h=F(0),F(M)/(2*b)
  for n in range(M-1,0,-1):l,h=low(F(n)/(2*b*(1+h)),10**45),up(F(n)/(2*b*(1+l)),10**45)
  fmin=1/(b*(1+h));assert fmin+hmin>0
  roots.append(dict(lo=str(low(a,10**28)),hi=str(up(b,10**28)),F_scaled_lower=str(low(fmin,10**25)),H_lower=str(low(hmin,10**25)),margin=str(low(fmin+hmin,10**25))))
  print(name,float(a),float(fmin+hmin))
 S1=sum((2*m+1)*v for m,v in enumerate(c)); assert S1>0
 # reference density n=3/(4pi) cost = .5 c0/sqrt(pi*a)+1.5 a*S1
 # choose rational a near optimal, verify directions.
 a={'d3_M6':F(281760443697,10**12),'d3_M16':F(78302283237,500000000000)}[name]
 C=c[0]/(2*sq(pl*a)[0])+F(3,2)*a*S1
 assert C<F(9,10)
 print(name,'Pmin',float(pmin),'a',a,'cost',float(C),'gain',float(F(9,10)-C))
 out.append(dict(name=name,c=list(map(str,c)),P=list(map(str,P)),R=list(map(str,R)),H=list(map(str,H)),S1=str(S1),a=str(a),C=str(up(C)),Pmin=str(low(pmin,10**15)),roots=roots))
print('RESULT',json.dumps(out,separators=(',',':')))
