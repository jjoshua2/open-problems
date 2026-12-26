import numpy as np
from itertools import combinations
from collections import Counter
N=7;n=2**N
def s(i,j):
 H=-np.eye(n)/4
 for b in range(n):
  a=b^((1<<i)|(1<<j))if ((b>>i)^(b>>j))&1 else b
  H[a,b]+=.5
 return H
# shared 0 is dimer corner on tile1, opposite undimered corner on tile2.
# each tile has local dimer (0,1) and (4,5), other diagonal pairs (2,3) and (0,6)
def patch(d,o):
 h=s(*d)+.8*sum(s(i,j)for i in d for j in o)
 # rank1 P both diagonal pairs triplet and all four total0
 X=s(*d)+.75*np.eye(n);Y=s(*o)+.75*np.eye(n)
 S=3*np.eye(n)+2*sum(s(i,j)for i,j in combinations(d+o,2))
 P=(S-2*np.eye(n))@(S-6*np.eye(n))/12@X@Y
 return h,P
ha,pa=patch((0,1),(2,3));hb,pb=patch((4,5),(0,6))

H=ha+hb;A=pa+pb;D=(pa-pb)@(pa-pb);S=A@A
U=-.432631487
for name,X in [('staggered Pdiff²',D),('uniform Psum²',S),('joint anticommutator',(pa@pb+pb@pa))]:
 print(name,'norm',np.linalg.eigvalsh(X)[-1])
 for sign in [1,-1]:
  best=(1e9,None)
  for t in np.geomspace(.0001,50,300):
   L=np.linalg.eigvalsh(H-sign*t*X)[0]
   b=(4*U-L)/t
   if b<best[0]:best=b,t
  print(sign,best)
