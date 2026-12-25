import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from itertools import combinations, permutations, product
from fractions import Fraction as F
import numpy as np, json
from pathlib import Path
def build(N):
 R=3;M=3*N
 states=np.array([i for i in range(1<<M) if i.bit_count()==M//2],dtype=np.int32)
 assert M in [9,12]
 mask=(1<<N)-1;full=(1<<M)-1
 def perm(x,p):return sum(((x>>(a*N))&mask)<<(b*N)for b,a in enumerate(p))
 maps=[]
 for par in ([1,-1]if M%2==0 else [1]):
  col=np.full(1<<M,-1,np.int32);sign=np.zeros(1<<M,np.int64);seen=set();n=0
  for x in states:
   x=int(x)
   if x in seen:continue
   orb=[(perm(x,p)^f,s)for p in permutations(range(3))for f,s in ([(0,1),(full,par)]if M%2==0 else [(0,1)])]
   seen.update(y for y,_ in orb)
   d={}
   for y,s in orb:
    if y in d and d[y]!=s:break
    d[y]=s
   else:
    for y,s in d.items():col[y]=n;sign[y]=s
    n+=1
  maps.append((col,sign,n))
 def compress(dst,coeff,m):
  col,sign,n=m;ok=(col[states]>=0)&(col[dst]>=0)
  out=np.zeros((n,n),np.int64);np.add.at(out,(col[dst[ok]],col[states[ok]]),sign[dst[ok]]*sign[states[ok]]*coeff[ok]);return out
 def dot(i,j,m):
  f=((states>>i)^(states>>j))&1
  return compress(states,1-2*f,m)+compress(states^(f*((1<<i)|(1<<j))),2*f,m)
 def eps(a,b,c):return 0 if len({a,b,c})<3 else (1 if (a,b,c) in [(0,1,2),(1,2,0),(2,0,1)]else -1)
 def words(i,j,a):return [(-eps(a,b,c),((i,b),(j,c)))for b,c in product(range(3),repeat=2)if eps(a,b,c)]
 def apply(q):
  dst=states.copy();coef=np.ones(len(states),np.int64);im=0
  for i,a in q:
   if a==0:dst^=1<<i
   elif a==1:dst^=1<<i;coef*=2*((states>>i)&1)-1;im+=1
   else:coef*=2*((states>>i)&1)-1
  assert im%2==0
  return dst,coef*((-1)**(im//2))
 def current(terms,m):
  O=np.zeros((m[2],m[2]),np.int64)
  for a,b in combinations(range(3),2):
   for terms_c in terms:
    for (x,u),(y,v)in product(terms_c,repeat=2):
     z=tuple((i+a*N,k)for i,k in u)+tuple((i+b*N,k)for i,k in v)
     dst,coef=apply(z);O+=compress(dst,x*y*coef,m)
  return O
 return maps,compress,dot,words,current,states

