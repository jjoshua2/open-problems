from fractions import Fraction as F
from math import factorial
import json
U=F('-0.493540241');MU=4*(U+F(3,4))
def lo(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def hi(x,S=10**12):return -lo(-x,S)
def expnegup(y):
 assert y>=0
 return 1/sum(y**k/factorial(k)for k in range(80))
def lnup1(x):
 assert 1<=x<=2
 z=(x-1)/(x+1)
 return 2*sum(z**(2*k+1)/(2*k+1)for k in range(40))+2*z**81/(81*(1-z*z))
def lnup(x):
 assert x>=1
 n=0
 while x>2:x/=2;n+=1
 return lnup1(x)+n*lnup1(F(2))
# Twice-spin labels; tensor four spin-1/2 by exact multiplicity recursion.
m={0:1}
for _ in range(4):
 n={}
 for a,k in m.items():
  for b in range(abs(a-1),a+2,2):n[b]=n.get(b,0)+k
 m=n
D=[m[2*s]*(2*s+1) for s in range(3)]
assert D==[2,9,5] and sum(D)==16
def p1(mu):return max(F(7,18)-mu/12,F('1.0038433')/3-F('.059')*mu)
def p2(mu):return min(mu/6,F(7,36)*mu-F(7,54))
def pair1(mu):return F(9,32)-mu/16
rows=[]
for ts,bs in [('0','0'),('.025','.742'),('.05','.7'),('.075','.659'),('.1','.618'),('.125','.579'),('.15','.54'),('.2','.468'),('.25','.402'),('.3','.341'),('.4','.237'),('.5','.149'),('.75','0'),('1','0'),('2','0')]:
 t,b=F(ts),F(bs);assert t*b<1
 z=hi(sum(d*expnegup(b*s*(s+1))for s,d in enumerate(D)),10**20)
 logz=hi(lnup(z),10**15)
 tr=hi((MU+t*logz)/(1-t*b),10**12)
 # For finite unprojected canonical Gibbs, H traceless => E(T)<=0 all T.
 mu=min(F(3),tr)
 dim=min(F(3),hi(MU+4*t*lnup(F(2))))
 rows.append(dict(T=str(t),b=str(b),logZ_upper=str(logz),raw_mu_upper=str(tr),mu_upper=str(mu),
  p1_lower=str(lo(p1(mu))),p2_upper=str(hi(p2(mu))),p1_pair_comparator=str(lo(pair1(mu))),
  p1_dimension_only=str(lo(p1(dim))),entropy_strict=mu<dim))
 print(t,'mu',float(mu),'p1',float(lo(p1(mu))),'p2',float(hi(p2(mu))),'dim',float(lo(p1(dim))))
print('UNIFORM all T p1',lo(p1(F(3))),float(lo(p1(F(3)))),'p2',hi(p2(F(3))),float(hi(p2(F(3)))))
print('RESULT',json.dumps(dict(U=str(U),MU=str(MU),uniform_p1=str(lo(p1(F(3)))),uniform_p2=str(hi(p2(F(3)))),rows=rows),separators=(',',':')))
