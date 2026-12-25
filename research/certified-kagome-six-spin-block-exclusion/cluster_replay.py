from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod
import json,time,resource
STEP=((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))
def neighbors(p):
 x,y=p
 return {(x+a,y+b)for a,b in STEP if (x+a)%2 or (y+b)%2}
def canon(S):
 out=[]
 for f in (False,True):
  T=[(y,x)if f else (x,y)for x,y in S]
  for _ in range(6):
   a=min(x for x,y in T)//2*2;b=min(y for x,y in T)//2*2
   out.append(tuple(sorted((x-a,y-b)for x,y in T)))
   T=[(x+y,-x)for x,y in T]
 return min(out)
def ring(c):
 assert not c[0]%2 and not c[1]%2
 return neighbors(c)
def apex(c):
 R=ring(c);return {q for p in R for q in neighbors(p)if q not in R}
R=ring((0,0));A=apex((0,0));assert len(R)==len(A)==6 and not R&A and all(max(abs(x),abs(y))<=2 for x,y in A)
assert all(sum(p in neighbors(a)for p in R)==2 for a in A)
# If apex of one hex lies in another ring, ring centers differ by at most3 in each coordinate; test complete finite relative offsets.
for x,y in product(range(-4,5,2),repeat=2):
 if (x,y)!=(0,0) and ring((x,y))&A:assert ring((x,y))&R
# exact finite geometric capacity: all possible centers with apex intersects S have coordinates within +/-2.
def caphex(p):
 p=set(p);opts=[]
 for x in range((min(a for a,b in p)-2)//2*2,(max(a for a,b in p)+2)//2*2+2,2):
  for y in range((min(b for a,b in p)-2)//2*2,(max(b for a,b in p)+2)//2*2+2,2):
   r=ring((x,y));w=len(p&apex((x,y)))
   if w and not r&p:opts.append((r,w))
 best=0
 def rec(i,R,w):
  nonlocal best
  if i==len(opts):best=max(best,w);return
  rec(i+1,R,w);r,z=opts[i]
  if not r&R:rec(i+1,R|r,w+z)
 rec(0,set(),0)
 return best
alpha=F(-867,2000);beta=F(673,20000)
S={canon({(1,0)}),canon({(0,1)}),canon({(1,1)})};counts=[];hexcount=0;certs=0;stat=[]
def ldl(A):
 # rational elimination, strict diagonal pivots. For H4 - threshold this is exact PSD witness.
 n=len(A);A=[[F(v)for v in row]for row in A];pmin=None
 for k in range(n):
  p=A[k][k];assert p>0,(k,p);pmin=p if pmin is None else min(p,pmin)
  for i in range(k+1,n):
   for j in range(i,n):
    z=A[i][j]-A[k][i]*A[k][j]/p;A[i][j]=A[j][i]=z
 return pmin
for n in range(1,7):
 counts.append(len(S));minimum=None
 for p in sorted(S):
  edges=[(i,j)for i,x in enumerate(p)for j,y in enumerate(p)if i<j and y in neighbors(x)]
  ishex=n==6 and len(edges)==6 and all(sum(i in z for z in edges)==2 for i in range(n))
  if ishex:
   hexcount+=1;assert any(set(p)==ring(c)for c in product(range(-2,8,2),repeat=2))
   g=-6
  else:g=caphex(p)
  threshold=alpha*n+beta*g
  states=[x for x in range(1<<n)if x.bit_count()==n//2];ix={x:i for i,x in enumerate(states)};A=[[F(0)for _ in states]for _ in states]
  for i,x in enumerate(states):
   for a,b in edges:
    if (x>>a^x>>b)&1:A[i][i]-=1;A[i][ix[x^(1<<a)^(1<<b)]]+=2
    else:A[i][i]+=1
   A[i][i]-=4*threshold
  assert all(A[i][j]==A[j][i]for i in range(len(A))for j in range(len(A)))
  pmin=ldl(A);minimum=pmin if minimum is None else min(minimum,pmin);certs+=1;stat.append((n,g,str(threshold),str(pmin),p))
 print('n',n,'clusters',len(S),'smallest positive pivot',str(minimum),flush=True)
 S={canon(set(p)|{q})for p in S for x in p for q in neighbors(x)if q not in p}
assert counts==[1,1,3,4,12,27] and hexcount==1 and certs==48
upper=F(-4339677,10000000);margin=alpha-upper;assert margin>0
print(json.dumps(dict(alpha=str(alpha),beta=str(beta),certificate_count=certs,geometry_count=counts,hexcount=hexcount,upper=str(upper),strict_per_site_gap=str(margin),maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))
