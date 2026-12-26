from collections import defaultdict, Counter
from fractions import Fraction as F
from moment import geometry
from functools import lru_cache
# p is tuple of (site,1=X/2=Y/3=Z). Pauli product phase i^a
def comm(a,b):
 x=dict(a);phase=0
 for i,j in b:
  k=x.get(i,0)
  if k==0:x[i]=j
  elif k==j:del x[i]
  else:
   phase+=(1 if (k,j) in ((1,2),(2,3),(3,1)) else 3)
   x[i]=6-k-j
 if phase%2==0:return None
 return tuple(sorted(x.items())),(1 if phase%4==1 else -1)
def build(mode,L=8,return_words=False):
 pts,E=geometry(L);N=len(pts)
 f=[(-1)**(x+(y if mode=='Q' else 0))for x,y in pts]
 active=[e for e in E if f[e[0]]!=f[e[1]]]
 # j_e = f_i J_e/(2sqrt N) (Y_i X_j-X_i Y_j)
 def c(e):
  i,j,_=e;return [(((i,2),(j,1)),f[i]),(((i,1),(j,2)),-f[i])]
 def h(e):
  i,j,_=e;return [((i,r),(j,r)) for r in [1,2,3]]
 out=defaultdict(lambda:[0]*4)
 for g in active:
  gs=set(g[:2])
  for b in E:
   bs=set(b[:2])
   if not gs&bs:continue
   # [h4_b,c2_g]=2i times real sum
   inner=defaultdict(int)
   for p in h(b):
    for q,w in c(g):
     z=comm(p,q)
     if z:inner[z[0]]+=z[1]*w
   for e in active:
    if not (gs|bs)&set(e[:2]):continue
    k=e[2]+b[2]+g[2]
    for p,w in c(e):
     for q,v in inner.items():
      if not v:continue
      z=comm(p,q)
      if z:out[z[0]][k]-=4*z[1]*w*v
 out={p:tuple(a) for p,a in out.items() if any(a)}
 counts=Counter(out.values())
 assert all(p and len(p)<=4 for p in out)
 return (N,counts,out) if return_words else (N,counts)
def cap(N,groups,J):
 return sum(n*abs(sum(a*J**k for k,a in enumerate(p))) for p,n in groups.items())/(16*N)
if __name__=='__main__':
 for mode in ['Q','stripe']:
  N,C=build(mode)
  print(mode,'nonzero Pauli strings',sum(C.values()),'coefficient classes',len(C),'caps',[str(cap(N,C,F(x)))for x in ['.1','.4','.5','.9','1']])
