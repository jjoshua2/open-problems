from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json,sys
from mpmath import iv
iv.dps=60
rho=F(13,36);d=1-2*rho
def up(x,s=10**12):return F(-(-x.numerator*s//x.denominator),s)
def dn(x,s=10**12):return -up(-x,s)
def exact(x,upper):
 s,m,e,b=x._mpi_[int(upper)];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def ivf(x):return iv.mpf(x.numerator)/x.denominator
@lru_cache(None)
def logup(x):return up(exact(-iv.ln(ivf(x)),True),10**16)
S=up(exact(iv.ln(iv.mpf(comb(36,13)))/36,True),10**16)
old={F(0):F(-7,9),F('.01'):F(-125143,161280),F('.1'):F(-439,576),F(1):F(-10811,14400),F(10):F(-4151,7200)}
new={**old,F(1):F(-1898387,2700000),F(10):F(-9018767,21600000)}
def interval(V,E,ls):
 lo=F(0);hi=2*rho
 for J,L in ls.items():
  if J>V:lo=max(lo,(L-E)/(J-V))
  elif J<V:hi=min(hi,(E-L)/(V-J))
 assert lo<=hi
 return lo,hi
def ppt(V,E,Clo,Chi):
 if V*Clo-E<0:return F(0)
 def feasible(B):
  a=V*V/4-1;b=-V*E/2-2*(d+2*B);c=d*d+E*E/4-(d+2*B)**2
  points=[Clo,Chi]
  if a>0 and Clo< -b/(2*a)<Chi:points.append(-b/(2*a))
  return min((a*x+b)*x+c for x in points)>=0
 if not feasible(F(0)):return F(0)
 a,b=0,500000000000
 while a<b:
  m=(a+b+1)//2
  if feasible(F(m,10**12)):a=m
  else:b=m-1
 return F(a,10**12)
def bound(V,E,ls):
 lo,hi=interval(V,E,ls)
 return [str(dn(lo)),str(up(hi)),str(ppt(V,E,lo,hi)),str(dn(rho*rho-hi/2)),str(dn(4*rho-1-2*hi))]
def matching(V,E,ls):
 lo,hi=interval(V,E,ls)
 # q references diagonal in |00>,|11>,|+>,|->; full rank and q+>=q-
 refs=[]
 for i in range(7):
  c=min(2*rho-F(1,10000),max(F(1,10000),lo+(hi-lo)*F(i,6)))
  b=rho-c/2
  # adaptive reference picks are arbitrary; fixed fractions suffice.
  for f in map(F,['0','.25','.5','.75','.9','.97']):
   z=f*b;q=(d+c/2,c/2,b+z,b-z);assert min(q)>0 and sum(q)==1 and q[2]>=q[3]
   refs.append(q)
 # Cross entropy upper at endpoints and kink of z=max(0,(VC-E)/4);
 # directed upper log coefficients maintain monotonicity (explicit check).
 points=[lo,hi]
 if lo<E/V<hi:points.append(E/V)
 best=S
 for q in refs:
  a,b,c,e=map(logup,q);assert c<=e
  vals=[]
  for C in points:
   z=max(F(0),(V*C-E)/4)
   # For feasible physical C, z≤rho-C/2. If not, upper affine extrapolation still dominates every feasible C.
   vals.append((a*(d+C/2)+b*C/2+(c+e)*(rho-C/2)+(c-e)*z)/2)
  best=min(best,max(vals))
 return best
CI=json.loads(sys.argv[1]);P=json.loads(sys.argv[2]);U={F(r['V']):F(r['U']) for r in CI if F(r['V'])!=10};U[F(10)]=F(P['U'])
out=[]
for V in sorted(U):
 for T in map(F,['0','.01','.025','.05','.1','.15','.2','.3','.5']):
  E=U[V]+T*S;before=bound(V,E,new);prior=bound(V,E,old)
  if T:
   for _ in range(5):
    M=matching(V,E,new)
    E=min(E,U[V]+T*M)
  after=bound(V,E,new)
  for i in (0,2,3,4):assert F(after[i])>=F(before[i])
  assert F(after[1])<=F(before[1])
  out.append(dict(V=str(V),T=str(T),old=prior,anchor=before,matching=after,Eupper=str(up(E)),improvements=[i for i,(a,b) in enumerate(zip(before,after)) if a!=b]))
  if T in (0,F('.025'),F('.05'),F('.1'),F('.2')):print('row',V,T,[float(F(x))for x in after],flush=True)
print('ROWS',json.dumps(out,separators=(',',':')))
