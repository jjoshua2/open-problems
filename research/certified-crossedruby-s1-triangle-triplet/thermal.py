from fractions import Fraction as F
from math import factorial
import json
U=F(-11641813,7812500);MU=4*(U+2)
assert U==F('-1.490152064')
def lo(x,S=10**12):return F(x.numerator*S//x.denominator,S)
def hi(x,S=10**12):return -lo(-x,S)
def exminus_hi(y):
 assert y>=0
 return 1/sum(y**k/factorial(k)for k in range(80))
def loghi1(x):
 assert 1<=x<=2
 z=(x-1)/(x+1)
 return 2*sum(z**(2*k+1)/(2*k+1)for k in range(40))+2*z**81/(81*(1-z*z))
def loghi(x):
 assert x>=1
 k=0
 while x>2:k+=1;x/=2
 return loghi1(x)+k*loghi1(F(2))
m={0:1}
for _ in range(4):
 n={}
 for a,k in m.items():
  for b in range(abs(a-1),a+2):n[b]=n.get(b,0)+k
 m=n
D=[m[s]*(2*s+1) for s in range(5)]
assert D==[3,18,30,21,9]
old_pair_p1=F(381769,2000000)-F(157,2000)*MU
ground=F(2,3)-MU/4
assert ground==(-F(4,3)-U)
rows=[]
for ts,bs in [('0','.507'),('.025','.479'),('.05','.457'),('.075','.436'),('.1','.416'),('.125','.397'),('.15','.378'),('.16','.371'),('.165','.367'),('.168','.366'),('.169','.365'),('.1695','.365'),('.17','.364')]:
 t,b=F(ts),F(bs);assert t*b<1
 z=hi(sum(d*exminus_hi(b*s*(s+1))for s,d in enumerate(D)),10**20)
 lp=hi(loghi(z),10**15)
 mu=hi((MU+t*lp)/(1-t*b),10**12)
 p=lo(F(2,3)-mu/4)
 basic=lo(F(2,3)-MU/4-t*loghi(F(3)))
 pair=lo(F(381769,2000000)-F(157,2000)*mu)
 rows.append(dict(T=str(t),b=str(b),logZ_upper=str(lp),mu_upper=str(mu),triplet_lower=str(max(F(0),p)),raw_lower=str(p),dimension_only=str(max(F(0),basic)),prior_pair=str(max(F(0),pair))))
 print(t,'mu',float(mu),'p1',p,float(p),'dim only',float(basic),'prior pair',float(pair))
print('ground',ground,float(ground),'old pair',old_pair_p1,float(old_pair_p1))
print('RESULT',json.dumps(dict(U=str(U),MU=str(MU),ground_triplet=str(ground),old_pair_triplet=str(old_pair_p1),rows=rows),separators=(',',':')))
