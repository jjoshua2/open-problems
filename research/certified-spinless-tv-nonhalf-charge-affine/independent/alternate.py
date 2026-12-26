import numpy as np,json,sys
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from math import isqrt
assert __debug__
N=36; coords=list(product(range(6),repeat=2))
# Independent column-major global labels and signed offsets
index={p:i for i,p in enumerate(coords)}
def cov(w):
 q=w['q'];Q=12;D=defaultdict(int)
 def xy(i):return (i%3,i//3)
 for k,h,z,c in w['coeff']:
  for flip in (False,True):
   def coord(i):a,b=xy(i);return (b,a) if flip else(a,b)
   for a,b in coords:
    def phys(i):
     x,y=coord(i);return index[((x+a)%6,(y+b)%6)]
    D[(k,tuple(sorted(phys(i)for i in h)),tuple(sorted(phys(i)for i in z)))]+=c
 D={k:v for k,v in D.items()if v}
 # Physical pair topology directly by residue vector, not sorted distance tests.
 E=defaultdict(set)
 for p in coords:
  i=index[p]
  for u,v in product(range(-2,3),repeat=2):
   if not(u or v):continue
   j=index[((p[0]+u)%6,(p[1]+v)%6)]
   E[tuple(sorted((abs(u),abs(v))))].add(tuple(sorted((i,j))))
 target={}
 for i in range(N):target['D',(),(i,)]=18*w['mu']
 for e in E[(0,1)]:target['D',(),e]=q*Q*w['V']
 res={}
 for t,P in E.items():
  values={D.get(('K',e,()),0)for e in P};assert len(values)==1;v=values.pop()
  for e in P:target['K',e,()]=v
  # residual hopping -t' on physical bond (negative local convention)
  for i,j in P:
   if i==0:res[j]=F(int(t==(0,1)))-F(v,q*Q)
   if j==0:res[i]=F(int(t==(0,1)))-F(v,q*Q)
 assert D=={k:v for k,v in target.items()if v}
 # Compute exact row Fourier character, all 36 momentum labels.
 ct=[F(1),F(1,2),F(-1,2),F(-1),F(-1,2),F(1,2)]
 band=[-sum(v*ct[(px*coords[j][0]+py*coords[j][1])%6]for j,v in res.items())for px,py in coords]
 assert len(band)==36 and sum(band)==0
 return sum(sorted(band)[:13])/36
def local(w,n):
 states=[v for v in range(512)if v.bit_count()==n];ix={v:i for i,v in enumerate(states)}
 A=np.zeros((len(states),len(states)),np.int64)
 for col,s in enumerate(states):
  for k,hop,spec,c in w['coeff']:
   assert len(set(hop+spec))==len(hop)+len(spec)
   if not all(s>>i&1 for i in spec):continue
   if k=='D':
    assert not hop;A[col,col]+=c
   else:
    i,j=sorted(hop);assert i!=j
    if (s>>i&1)==(s>>j&1):continue
    sign=(-1)**sum(s>>m&1 for m in range(i+1,j))
    A[ix[s^(1<<i)^(1<<j)],col]-=c*sign
 assert np.array_equal(A,A.T)
 return A
def gram(A,b):
 # different Cholesky proposal, all residual entries computed Python arbitrary int.
 n=len(A);C=A.copy();C[np.diag_indices(n)]-=b
 S=min(8192,isqrt((2**50-1)//max(1,int(np.max(abs(C))))))
 R=np.rint(np.linalg.cholesky(C.astype(float)-131*np.eye(n))*S)
 assert np.all(np.isfinite(R)) and np.max(abs(R))<2**50
 R=R.astype(np.int64)
 D=[[int(C[i,j])*S*S-sum(int(a)*int(b)for a,b in zip(R[i],R[j]))for j in range(n)]for i in range(n)]
 assert all(D[i][j]==D[j][i]for i in range(n)for j in range(n))
 margin=min(2*D[i][i]-sum(map(abs,D[i]))for i in range(n));assert margin>0
 return margin
for w in json.load(sys.stdin):
 ef=cov(w);pen=F(18*w['mu']*13,w['q']*12*36)
 marg=[]
 for n,b in enumerate(w['B']):
  A=local(w,n);marg.append(gram(A,b));print('ALT',w['V'],n,len(A),marg[-1])
 e=F(2*min(w['B']),w['q']*12)+ef-pen
 print('RESULT',w['V'],ef,pen,e,36*e,min(marg))
