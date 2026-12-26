import itertools, functools
from fractions import Fraction as F
import numpy as np
X=np.array([[0,1],[1,0]],dtype=np.int64);Y=np.array([[0,-1],[1,0]],dtype=np.int64);Z=np.diag([1,-1]).astype(np.int64)
I=np.eye(2,dtype=np.int64)
def embed(n,i,A,j,B):
 out=np.ones((1,1),np.int64)
 for k in range(n):out=np.kron(out,A if k==i else B if k==j else I)
 return out
def comm(a,b):return a@b-b@a
@functools.lru_cache(None)
def mnorm(edges):
 n=max(max(e) for e in edges)+1
 e,h,g=edges
 def c(ij):
  i,j=ij;return embed(n,i,Y,j,X)-embed(n,i,X,j,Y)
 def b(ij):
  i,j=ij;return embed(n,i,X,j,X)-embed(n,i,Y,j,Y)+embed(n,i,Z,j,Z)
 # Y denotes the real antisymmetric matrix with physical Pauli Y=iY.
 # Two imaginary currents yield minus. All int64 entries; dimension <=16 and
 # each single term entries <=3, nested products <2^20 (far below overflow).
 M=-comm(c(e),comm(b(h),c(g)))
 assert np.max(np.abs(M))<2**20
 # true row absolute sums, Hermitian matrix
 A=M;assert np.array_equal(A,A.T)
 return F(int(np.max(np.sum(np.abs(A),axis=1))),16)
def geometry(L=8):
 N=L*L
 pts=list(itertools.product(range(L),repeat=2));idx={p:i for i,p in enumerate(pts)}
 E=[]
 for typ,dirs in enumerate([[(1,0),(0,1)],[(1,1),(1,-1)]]):
  ed=set()
  for i,(x,y) in enumerate(pts):
   for a,b in dirs:ed.add(tuple(sorted((i,idx[((x+a)%L,(y+b)%L)]))))
  assert len(ed)==2*N
  E+= [(u,v,typ) for u,v in sorted(ed)]
 assert len({(i,j)for i,j,k in E})==4*N
 return pts,E
def moments(mode,L=8):
 pts,E=geometry(L);N=len(pts)
 f=[(-1)**(x+(y if mode=='Q' else 0))for x,y in pts]
 active=[e for e in E if f[e[0]]!=f[e[1]]]
 assert [sum(k==a for _,_,k in active)for a in [0,1]]==([2*N,0] if mode=='Q' else [N,2*N])
 c=[F(0)]*4;old=[F(0)]*4;counts=[0]*4
 for g in active:
  gs=set(g[:2])
  for h in E:
   hs=set(h[:2])
   if not gs&hs:continue
   union=gs|hs
   for e in active:
    es=set(e[:2])
    if not union&es:continue
    vertices=sorted(es|union);idx={v:i for i,v in enumerate(vertices)}
    a=tuple(tuple(idx[v]for v in edge[:2])for edge in [e,h,g])
    k=e[2]+h[2]+g[2]
    c[k]+=mnorm(a)/N;old[k]+=F(3,N);counts[k]+=1
 return c,old,counts
if __name__=='__main__':
 for m in ['Q','stripe']:
  print(m,moments(m))
 print('cache',mnorm.cache_info())
