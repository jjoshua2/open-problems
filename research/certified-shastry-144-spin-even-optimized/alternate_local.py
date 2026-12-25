# Independent physical local operator generation: use destination-bit gather and
# explicit even-even/odd-odd Shastry plaquette dimers rather than partner map.
import numpy as np
from itertools import product,combinations
N=16;D=1<<N;words=np.arange(D,dtype=np.int64);pw=2**np.arange(N,dtype=np.int64)
digits=((words[:,None]>>np.arange(N))&1);charges=digits.sum(axis=1)-8
sites=list(product(range(4),range(1,5)));I={p:i for i,p in enumerate(sites)}
def weight(a,b):
 x,y=a;u,v=b
 if abs(x-u)+abs(y-v)==1:return 4
 if abs(x-u)==abs(y-v)==1:
  c,d=min(x,u),min(y,v)
  if c%2==d%2==0 and (x-u)*(y-v)>0:return 5
  if c%2==d%2==1 and (x-u)*(y-v)<0:return 5
 return 0
edges=[(i,j,weight(a,b))for (i,a),(j,b) in combinations(enumerate(sites),2)if weight(a,b)]
assert len(edges)==28
ext=[i for i,(x,y)in enumerate(sites)if x in (0,3)or y in (1,4)]
def apply(V,i,t):
 mask=1<<i
 if t=='Z':return V*(2*((words>>i)&1)-1).reshape((D,)+(1,)*(V.ndim-1))
 yes=((words&mask)!=0)==(t=='P')
 R=np.zeros_like(V);R[yes]=V[words[yes]^mask];return R
def corr(V,i,j):
 s=2*(((words>>i)^(words>>j))&1)
 R=V*(1-s).reshape((D,)+(1,)*(V.ndim-1));m=s!=0
 R[m]+=2*V[words[m]^(1<<i)^(1<<j)]
 return R
def H(V):
 R=np.zeros_like(V)
 for i,j,w in edges:R+=w*corr(V,i,j)
 return R
def raw(q,keys):
 rr=[]
 for i,t,j in keys:
  if t=='I':v=q.copy()
  elif t=='C':v=corr(q,i,j)
  else:
   v=apply(q,i,t)
   if j:v=H(v)+130*v
  rr.append(v)
 return np.column_stack(rr)
def getkeys(mode):
 assert mode=='F'
 return [(0,'I',0)]+[(i,t,k)for i in ext for t in 'ZPM' for k in (0,1)]+[(i,'C',j)for i,j in combinations(ext,2)]
def charge(t):return {'I':0,'C':0,'Z':0,'P':1,'M':-1}[t]
