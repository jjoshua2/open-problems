from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import comb
import numpy as np
# total spin direct S+ and S_z, all 16 local occupation words
R=np.zeros((16,16),dtype=np.int64)
for s in range(16):
 for i in range(4):
  if not(s>>i&1):R[s^(1<<i),s]=1
m=np.array([s.bit_count()-2 for s in range(16)])
Q=2*(R.T@R+np.diag(m*(m+1)));I=np.eye(16,dtype=np.int64)
# two independent singlet coverings (01)(23),(02)(13)
def dimers(pairs):
 a=np.zeros(16,dtype=np.int64)
 for bits in product([0,1],repeat=2):
  s=0;val=1
  for (i,j),r in zip(pairs,bits):
   s|=1<<(i if r else j);val*=1 if r else -1
  a[s]=val
 return a
A=np.column_stack([dimers([(0,1),(2,3)]),dimers([(0,2),(1,3)])])
G=A.T@A;det=int(G[0,0]*G[1,1]-G[0,1]*G[1,0]);assert det>0
adj=np.array([[G[1,1],-G[0,1]],[-G[1,0],G[0,0]]]);num=A@adj@A.T
assert np.array_equal(Q@num,np.zeros_like(Q)) and np.array_equal(num@num,det*num)
assert np.array_equal(48*num,det*((Q-4*I)@(Q-12*I)))
# spin2 projector onto symmetric Dicke row per magnetization; denominator 12 divisible by 1,4,6.
P2=np.zeros((16,16),dtype=np.int64)
for a,b in product(range(16),repeat=2):
 k=a.bit_count()
 if k==b.bit_count():P2[a,b]=12//comb(4,k)
assert np.array_equal(P2@P2,12*P2) and np.trace(P2)==60
assert np.array_equal(12*det*Q-48*det*I+48*num,8*det*P2)
# independent nearest/diagonal geometry: each NN exactly two plaquettes, each NNN exactly one
counts=Counter()
for x,y in product(range(8),repeat=2):
 p=[(x,y),((x+1)%8,y),(x,(y+1)%8),((x+1)%8,(y+1)%8)]
 for a,b in combinations(p,2):counts[tuple(sorted((a,b)))]+=1
expected={}
for a,b in combinations(list(product(range(8),repeat=2)),2):
 dx=min((a[0]-b[0])%8,(b[0]-a[0])%8);dy=min((a[1]-b[1])%8,(b[1]-a[1])%8)
 if dx+dy==1:expected[(a,b)]=2
 elif dx==dy==1:expected[(a,b)]=1
assert counts==expected and len(counts)==256
print("independent S+/Dicke grammar rank2 singlet projector, exact PSD, geometry PASS",det)
# verified exact row values: derive secant separately with explicit Hdiag average lower
L={F(13,25):-F(251459523,500000000),F(13,20):-F(102231992549,200000000000)}
for j,U,k in [(F(1,2),-F(242898767,500000000),F(13,25)),(F(13,25),-F(482285003,10**9),F(13,20)),(F(11,20),-F(238508103,500000000),F(13,20))]:
 d=(L[k]-U)/(k-j); hp=U-(j-F(1,2))*d;s2=3+4*hp;p0=1-s2/2
 assert p0>0
 print("plaquette",j,k,str(s2),str(p0))
