"""Exact symbolic moving-frame trace derivative and integration by parts."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache

def add(a,b,sc=F(1)):
 r=defaultdict(F,a)
 for k,v in b.items():r[k]+=sc*v
 return {k:v for k,v in r.items()if v}
def L(p):
 r=defaultdict(F)
 for w,c in p.items():
  for j,(n,s)in enumerate(w):r[w[:j]+((n+1,s),)+w[j+1:]]+=s*c
 return {k:v for k,v in r.items()if v}
@cache
def D(n):
 if n==0:return {((1,1),):F(1,2)}
 return add(add(L(D(n-1)),{((0,1),(0,-1),(n-1,1)):F(-1)}),{((n-1,1),(0,-1),(0,1)):F(-1)})
def adj(w):return tuple((n,-s)for n,s in w[::-1])
def canon(w):
 a=adj(w);return min([w[i:]+w[:i]for i in range(len(w))]+[a[i:]+a[:i]for i in range(len(a))])
def trace(p):
 r=defaultdict(F)
 for w,c in p.items():r[canon(w)]+=c
 return {k:v for k,v in r.items()if v}
def Der(p):
 r=defaultdict(F)
 for w,c in p.items():
  for j,(n,s) in enumerate(w):
   for v,x in D(n).items():
    if s==-1:v=adj(v)
    r[w[:j]+v+w[j+1:]]+=c*x
 return trace(r)
def ibp(p,M=3):
 # trace of commutator is zero; remove maximal-rank terms.
 r=dict(p)
 while any(max(n for n,s in w)>M for w in r):
  w=max((w for w in r if max(n for n,s in w)>M),key=lambda w:max(n for n,s in w));c=r.pop(w)
  i=max(range(len(w)),key=lambda i:w[i][0]);n,s=w[i]
  v=w[:i]+((n-1,s),)+w[i+1:]
  r=add(r,trace({v[:j]+((v[j][0]+1,v[j][1]),)+v[j+1:]: F(-s*v[j][1])*c for j in range(len(v))if j!=i}))
 return r
p={((0,1),(0,-1)):F(1)}
for _ in range(6):p=Der(p)
p=ibp(p)
# Original competitor expression. Letters lower-case denote adjoints.
def word(s):return tuple(("YABD".index(x.upper()),1 if x.isupper()else -1)for x in s)
Q=[("Dd",1),("AdYy",F(-121,8)),("AyYd",F(-121,8)),("AyDy",F(-15,8)),("AaAa",F(-23,4)),("AaBy",F(-23,2)),("AbYa",F(-23,2)),("AbAy",F(-51,2)),("BbYy",F(-87,8)),("ByYb",F(-87,8)),("ByBy",F(-47,8)),("AaYyYy",106),("AyYyYa",106),("AyAyYy",182),("AyYaYy",135),("ByYyYy",191),("YyYyYyYy",-272)]
q=defaultdict(F)
for w,c in Q:q[canon(word(w))]+=c
def show(p):
 for w,c in sorted(p.items()):print(''.join("YABD"[n]if s==1 else "yabd"[n]for n,s in w),c)
print('computed');show(p);err=add(p,q,-1);print('difference');show(err)
# Trace identities with multiset length4/order4 or length6/order2: Tr L(word)=0.
# Build all possible alternating words of total weighted degree7, exact linear span; quotient difference.
from itertools import product
import sympy as sp
rel=[]
for length in (2,4,6):
 for ns in product(range(7-length+1),repeat=length):
  if sum(ns)!=7-length:continue
  w=tuple((n,1 if j%2==0 else -1)for j,n in enumerate(ns))
  rel.append(ibp(trace(L({w:F(1)}))))
keys=sorted(set(err)|set().union(*map(set,rel)))
A=sp.Matrix([[sp.Rational(r.get(k,0))for r in rel]for k in keys])
b=sp.Matrix([sp.Rational(err.get(k,0))for k in keys])
assert A.rank()==A.row_join(b).rank()
print('κ8 exact trace-word identity PASS, residual lies in trace commutator span',len(err),len(rel),A.rank())
