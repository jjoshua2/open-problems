from fractions import Fraction as F
from itertools import product
from math import comb
from collections import Counter
from decimal import Decimal,localcontext,ROUND_CEILING
import json,sys
import sympy as sp
A,B,C,D=map(json.loads,sys.argv[1:5])
# A matching, B original compression/rank, C exact alpha, D author selected.
L={F('.01'):F(-125143,161280),F('.1'):F(-439,576),F(1):F(-1898387,2700000),F(10):F(-9018767,21600000)}
sites=[(x,y)for x in range(6)for y in range(6)]
def nn(u,v):return sorted(((u[0]-v[0])%6,(u[1]-v[1])%6)) in ([0,1],[0,5])
aa=[u for u in sites if sum(u)%2==0];bb=[u for u in sites if sum(u)%2]
K=sp.Matrix([[int(nn(u,v))for v in bb]for u in aa])
assert K.rows==K.cols==18 and sum(K)==72 and all(sum(K[i,j] for j in range(18))==4 for i in range(18))
x=sp.Symbol('x')
assert sp.expand((K*K.T).charpoly(x).as_expr()-x**5*(x-1)**4*(x-4)**4*(x-9)**4*(x-16))==0
# Literal paired momenta via orbit representative, not author tuple sorting.
c=[2,1,-1,-2,-1,1];m={v:-c[v[0]]-c[v[1]]for v in sites}
seen=set();sig=[]
for v in sites:
 if v in seen:continue
 w=((v[0]+3)%6,(v[1]+3)%6);seen.update([v,w]);assert m[v]==-m[w];sig.append(abs(m[v]))
assert len(seen)==36 and Counter(sig)=={0:5,1:4,2:4,3:4,4:1}
assert sum(sorted(m.values())[:13])==-28 and sorted(m.values())[13]==0
assert sum(sorted([s*s for s in sig],reverse=True)[:13])==72
# Direct 8192 sign masks via iterative energy shift and parity inversion, no binomial count polynomial.
best=[F(0)]*57;npat=0
for n in product(*(range(Counter(sig)[s]+1)for s in range(5))):
 if sum(n)!=13:continue
 nPat=npat+1;npat=nPat
 weights=[j for j in range(5) for _ in range(n[j])]
 energies=[(-sum(weights),0)]
 for s in weights:energies += [(e+2*s,1-p)for e,p in energies]
 assert len(energies)==8192
 H=[[0,0]for _ in range(57)]
 for e,p in energies:
  assert -28<=e<=28;H[e+28][p]+=1
 counts=[0,0]
 for d,h in enumerate(H):
  counts[0]+=h[0];counts[1]+=h[1];best[d]=max(best[d],F(max(counts),4096))
assert npat==88 and best==list(map(F,C))
print('geometry/eigen/paired occupancy parity direct PASS',npat,'patterns',len(best),'alpha')
def ceil(q):return F((q*10**12).__ceil__(),10**12)
def compress(l,e):
 if e>=0:return F(1)
 def excl(p):
  w=l*(1-p)-e;return w>0 and w*w>288*p*(1-p)
 assert l<=e and excl(F(1)) and not excl(F(0))
 # Strict event invalid region may begin at equality; ceiling conservative.
 a=0;b=10**12
 while a<b:
  m=(a+b)//2
  if excl(F(m,10**12)):b=m
  else:a=m+1
 assert excl(F(a,10**12)) and (not a or not excl(F(a-1,10**12)))
 return F(a,10**12)
def rankcap(V,T):
 if T==0:return F(1)
 v=F(72*13*12,36*35)*V; l=36*L[V]; e=(v-l)/T
 with localcontext()as c:
  c.prec=80;c.rounding=ROUND_CEILING
  Q=lambda x: Decimal(x.numerator)/Decimal(x.denominator)
  p=(Q(F(2*comb(18,13),comb(36,13)))*Q(e).exp().next_plus())
  return min(F(1),ceil(F(p)))
def spec(a,q):
 if q>=1-a:return F(1)
 off=a*(1-q)+(1-a)*q; rad=4*a*(1-q)*(1-a)*q
 # exact independent ceiling without sqrt, equality allowed
 lo=0;hi=10**12
 def ok(m):
  p=F(m,10**12)-off
  return p>=0 and p*p>=rad
 assert ok(hi)
 while lo<hi:
  m=(lo+hi)//2
  if ok(m):hi=m
  else:lo=m+1
 assert ok(lo) and (not lo or not ok(lo-1))
 return F(lo,10**12)
mapA={(F(r['V']),F(r['T'])):r for r in A}
mapB={(F(r['V']),F(r['T'])):r for r in B}
for b in B:
 V,T=F(b['V']),F(b['T']); rank=rankcap(V,T)
 assert rank==F(b['rank'])
 if (V,T)in mapA:
  e=36*F(mapA[V,T]['Eupper']); p=compress(36*L[V],e);assert p==F(b['compression'])
 else:assert b['compression'] is None;p=F(1)
 assert F(b['selected'])==min(p,rank)
assert len(A)==36 and len(B)==60 and sum(F(b['selected'])<1 for b in B)==48
print('compression/rank exact all60,48 strict PASS; dimension',comb(36,13),'rank',2*comb(18,13))
wins=0
for d in D:
 V,T=F(d['V']),F(d['T']);r=mapA[V,T];b=mapB[V,T]
 deficit=36*(F(r['Eupper'])-V*F(r['matching'][0]))+28
 assert deficit>=0 and deficit==F(d['Kdeficit']) and F(d['old'])==F(b['selected'])
 candidates=[(F(1),-1,F(1),F(1))]
 for k,a in enumerate(best[:-1]):
  q=min(F(1),deficit/(k+1));p=spec(a,q)
  candidates.append((p,k,a,q))
 p,k,a,q=min(candidates)
 assert (p,k,a,q)==(F(d['spectral']),d['d'],F(d['alpha']),F(d['q']))
 assert min(p,F(d['old']))==F(d['selected'])
 wins+=p<F(d['old'])
assert len(D)==36 and wins==10
print('all36 spectral integer-grid binary exact,10 strict/26 nonwins PASS')
