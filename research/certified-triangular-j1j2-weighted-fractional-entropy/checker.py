
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import factorial
import json
NN={(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)}
N2={(1,1),(2,-1),(1,-2),(-1,-1),(-2,1),(-1,2)}
L=20;V=list(product(range(L),repeat=2))
def plus(p,q):return tuple((a+b)%L for a,b in zip(p,q))
def key(a,b):return tuple(sorted((a,b)))
E=[{key(p,plus(p,q))for p in V for q in shell}for shell in [NN,N2]]
assert list(map(len,E))==[1200,1200] and not E[0]&E[1]
S=[(0,0)]+sorted(NN);n=len(S)
local=[[(i,j)for i,j in combinations(range(n),2)if tuple(a-b for a,b in zip(S[i],S[j]))in shell]for shell in [NN,N2]]
assert list(map(len,local))==[12,6]
sc=Counter();ec=[Counter(),Counter()]
for p in V:
 s=[plus(p,q)for q in S];assert len(set(s))==7
 sc.update(s)
 for k in range(2):
  ec[k].update(key(s[i],s[j])for i,j in local[k])
assert sc==Counter({p:7 for p in V})
assert ec[0]==Counter({e:4 for e in E[0]}) and ec[1]==Counter({e:2 for e in E[1]})
# exact cover removed patch negative control
sc.subtract(S and [plus(V[0],q)for q in S]);assert sc!=Counter({p:7 for p in V})
# Hstar= NN SdotS + (1/4) NNN SdotS; integer M=16Hstar.
weights=[(i,j,w)for shell,w in zip(local,[4,1])for i,j in shell]
B=3*sum(w for i,j,w in weights);assert B==162
K=128;mom=[0]*(K+1)
for k in range(n+1):
 states=[sum(1<<i for i in c)for c in combinations(range(n),k)]
 idx={x:i for i,x in enumerate(states)};d=len(states)
 A=[]
 for x in states:
  row=Counter({idx[x]:B})
  for i,j,w in weights:
   diff=(x>>i^x>>j)&1
   row[idx[x]]-=w*(1-2*diff)
   if diff:row[idx[x^(1<<i)^(1<<j)]]-=2*w
  A.append(dict(row))
 assert all(v==A[j].get(i,0)for i,r in enumerate(A)for j,v in r.items())
 P=[[int(i==j)for j in range(d)]for i in range(d)]
 for m in range(K+1):
  tr=sum(P[i][i]for i in range(d));assert tr>=0 and tr<=d*(2*B)**m;mom[m]+=tr
  if m==K:break
  P=[[sum(v*P[j][t]for j,v in A[i].items())for t in range(d)]for i in range(d)]
assert mom[0]==128 and mom[1]==128*B
Q=10**30
def frac_hi(x):return F(-(-x.numerator*Q//x.denominator),Q)
def log_unit_hi(x):
 assert 1<=x<=2;z=(x-1)/(x+1);p=z;s=F(0)
 for k in range(48):s+=p/(2*k+1);p*=z*z
 return frac_hi(2*(s+p/(97*(1-z*z))))
log2hi=log_unit_hi(F(2))
def log_hi(x):
 assert x>=1;k=0
 while x>2:x/=2;k+=1
 return log_unit_hi(frac_hi(x))+k*log2hi
def logZ_hi(a):
 t=a/16;x=t*2*B;assert 0<x<K+2
 z=sum(F(v)*t**m/factorial(m)for m,v in enumerate(mom))
 tail=128*x**(K+1)/factorial(K+1)/(1-x/(K+2))
 return log_hi(frac_hi(z+tail))-t*B
U=F("-471800042721009721846765369874838113076601729695415631457/983672913087124524851785819832816746454912289523251539200")
rows=[]
for name,alpha,lam,old in [("depth7",F(-59,125),F(11,8),F(10901,10**6)),("depth6",F(-89,200),F(123,100),F(49472,10**6))]:
 a=logZ_hi(lam)/7;b=4*lam/7;c=a+b*alpha;gap=alpha-U
 assert 0<c<log2hi
 grid=10**6;T=F((gap/c*grid).numerator//(gap/c*grid).denominator,grid)
 exactglobal=F((gap/log2hi*grid).numerator//(gap/log2hi*grid).denominator,grid)
 assert T>exactglobal>=old and 1-T*b>0 and U+T*c<alpha
 assert U+(T+F(1,grid))*c>=alpha and 1-10*b<0
 rows.append(dict(id="J1J2/triangular_400_P_0.125",source="783862ff87f7eb6c718546135f47cf6588de19a4",class_name=name,U=str(U),alpha=str(alpha),lambda_=str(lam),entropy_cap_at_alpha=str(c),a=str(a),b=str(b),previous=str(old),global_ln2=str(exactglobal),temperature=str(T),strict_margin=str(alpha-U-T*c)))
print(json.dumps(dict(site_cover=7,bond_cover=[4,2],local_edges=list(map(len,local)),rows=rows,trace_moments=list(map(str,mom))),indent=2))
