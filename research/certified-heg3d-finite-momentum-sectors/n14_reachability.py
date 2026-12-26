from itertools import product,combinations_with_replacement,permutations
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
C=F('0.898334805074170')
def atan(q,n):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),40);c,d=atan(F(1,239),20);pl,ph=16*a-4*d,16*b-4*c
def root(x,n):
 s=10**20;l,h=0,s
 while F(h,s)**n<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,s)**n<=x:l=m
  else:h=m
 return F(l,s),F(h,s)
def coeff(N):
 l=root(4*pl*N/3,3)[0];h=root(4*ph*N/3,3)[1]
 return 2*pl*pl/(N*h*h),2*ph*ph/(N*l*l),h
# Prior independently verified conservative N14 HF source (closed-shell ex=51/2, xi<-11/4).
n14=coeff(14)
# xi upper strict via Gaussian tail as in original spin calibration.
from math import factorial
q=F(1,20);assert sum(pl**i/factorial(i)for i in range(16))>20 and 2/pl*((1+2*q/(1-q**3))**3-1)<F(1,4)
hf_c=F(11,8)/n14[2]+F(51,2)/(14*ph*n14[2])
def ceil(x):return -((-x.numerator)//x.denominator)
def parityceil(x,p):
 a=ceil(x);return a+(a-p)%2
def tangents(N):
 V=[p for p in product(range(-4,5),repeat=3)]
 out=[]
 for t in combinations_with_replacement(range(9),3):
  m=tuple(reversed(t));a=sorted(8*sum(x*x for x in p)-sum(x*y for x,y in zip(m,p))for p in V)
  assert a[N//2-1]<160
  out.append((m,2*sum(a[:N//2])))
 T0=next(x for m,x in out if m==(0,0,0))//8
 # Free reference is closed shell for all chosen populations, exact uniqueness at min kinetic.
 v=sorted(sum(x*x for x in p)for p in V);assert v[N//2-1]<v[N//2]
 assert 2*sum(v[:N//2])==T0
 # Pack exact tangent+integral parity in sorted momentum representatives.
 rows=[]
 for p in combinations_with_replacement(range(N//2+1),3):
  p=tuple(reversed(p));mmax=max(b+sum(x*y for x,y in zip(m,p))for m,b in out)
  a=parityceil(F(mmax,8),sum(p)%2)
  if any(p):a=max(a,parityceil(F(T0+1),sum(p)%2))
  # generic continuous momentum inequality T>=|P|²/N and closed shell+parity.
  old=parityceil(F(sum(x*x for x in p),N),sum(p)%2)
  old=max(old,parityceil(F(T0+int(any(p))),sum(p)%2))
  count=len(set(permutations(p)))*2**sum(x!=0 for x in p)
  rows.append((p,a,old,count))
 assert sum(n for p,a,o,n in rows)==(N+1)**3
 return T0,rows
from itertools import combinations,product
from collections import defaultdict
# For SC14 closed shell, exact reachable kinetic excitations up to 8 integer shell units.
Dmax=8
low=[p for p in product(range(-1,2),repeat=3)if sum(x*x for x in p)<=1];assert len(low)==7
V=sorted((sum(x*x for x in p),p)for p in product(range(-3,4),repeat=3)if 2<=sum(x*x for x in p)<=1+Dmax)
D={(0,0,0):0}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
for h in range(1,8):
 holes=[(sum(sum(x*x for x in p)for p in H),tuple(sum(p[j]for p in H)for j in range(3))) for H in combinations(low,h)]
 Emax=Dmax+max(a for a,b in holes)
 if sum(v for v,p in V[:h])>Emax:continue
 # Collapse identical particle momentum+energy with existential subset; no reliance on count multiplicity.
 particles=set()
 def rec(i,n,e,p):
  if n==0:particles.add((e,p));return
  for j in range(i,len(V)-n+1):
   if e+sum(v for v,p in V[j:j+n])>Emax:break
   a,b=V[j];rec(j+1,n-1,e+a,add(p,b))
 rec(0,h,0,(0,0,0))
 for e,p in particles:
  for a,b in holes:
   if e-a>Dmax:continue
   k=add(p,tuple(-x for x in b));D[k]=min(D.get(k,999),e-a)
 print('holes',h,'particle pairs',len(particles),'reachable one spin momenta',len(D),flush=True)
assert all(v>=0 for v in D.values())
T={}
for p,a in D.items():
 for q,b in D.items():
  if a+b<=Dmax:
   z=add(p,q);T[z]=min(T.get(z,999),a+b)
for d in range(Dmax+1):
 P={p for p,v in T.items()if v<=d and all(abs(x)<=7 for x in p)}
 print(d,len(P),max(sum(x*x for x in p)for p in P),flush=True)

T0,rows=tangents(14)
for d in range(9):
 A={p for p,t,o,n in rows if t<=T0+d}
 P={tuple(sorted(map(abs,p),reverse=True))for p,v in T.items()if v<=d and all(abs(x)<=7 for x in p)}
 assert A==P
 print('exact N14 low-energy kinetic reachability equals tangent parity at d',d,'shapes',len(A),flush=True)
