from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from collections import Counter
from functools import lru_cache
import sys,json
S=10**110
def ceilf(x):return -(-x.numerator*S//x.denominator)
def floorf(x):return x.numerator*S//x.denominator
def ceildiv(x,y):return -(-x//y)
def expneg(t):
 # positive exp lower and geometric upper; direct scaling by t<1/4 then reciprocal.
 u=t;steps=0
 while u>F(1,4):u/=2;steps+=1
 z=sum(u**i/factorial(i)for i in range(121));tail=u**121/factorial(121)/(1-u/122)
 a,b=floorf(z),ceilf(z+tail)
 for _ in range(steps):a=a*a//S;b=ceildiv(b*b,S)
 assert a>0
 return ceildiv(S*S,a)
def log_bounds(z):
 assert z>=1
 k=0
 while z>2:z/=2;k+=1
 def atan(a):
  t=(a-1)/(a+1);u=t*t
  l=2*sum(t*u**i/F(2*i+1)for i in range(75))
  return l,l+2*t*u**75/(151*(1-u))
 a,b=atan(z);c,d=atan(F(2));return a+k*c,b+k*d
@lru_cache(None)
def alt(N,tau,K=8):
 Q=sorted(sum(i*i for i in p)for p in product(range(-K,K+1),repeat=3)if N==54 or sum(p)%2==0)
 n=27;occ=Q[:n];mu=occ[-1];k0=sum(occ);assert mu<(K+1)**2
 ref=[0]+[sum(occ[:k])for k in range(1,n+1)]
 x=expneg(1/tau)
 @lru_cache(None)
 def powx(k):
  assert k>=0
  if not k:return S
  a=powx(k//2);a=ceildiv(a*a,S)
  if k%2:a=ceildiv(a*x,S)
  return a
 # Direct elementary canonical DP normalized to k-particle minimum, rather than particle-hole product.
 dp=[S]+[0]*n
 for i,q in enumerate(Q):
  for k in range(min(i+1,n),0,-1):
   if k==i+1:dp[k]=S
   else:dp[k]+=ceildiv(dp[k-1]*powx(q-occ[k-1]),S)
 a=powx((K+1)**2);b=powx(2*K+3)
 theta=F(S+2*sum(powx(j*j)for j in range(1,K+1)),S)+F(2*a,S-b)
 tail=F(6*powx((K+1)**2-mu),S-b)*theta*theta
 # virtual tail relative to chemical potential; direct n-j coefficient normalized to its own reference.
 z=F(0)
 for j in range(n+1):
  gap=j*mu+ref[n-j]-ref[n];assert gap>=0
  z+=F(dp[n-j],S)*tail**j/factorial(j)*F(powx(gap),S)
 return k0,mu,log_bounds(F(ceilf(z),S))[1]
A=json.load(open(sys.argv[1]));B=json.load(open(sys.argv[2]))
for z in B:
 N=int(z['id'].split('_')[1]);tau=F(z['tau']);s=N//27
 k,mu,lg=alt(N,tau)
 assert z['K0']==s*k and z['mu']==mu
 assert lg*s<=F(z['logZ'])
 print('alternate direct canonical trace upper independently <=author',z['id'],z['tau'],float(F(z['logZ'])-lg*s),flush=True)
print('all40 exact reference counts and log upper controls PASS')
