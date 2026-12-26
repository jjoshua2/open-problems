import numpy as np
from itertools import combinations
N=8;n=2**N
def ss(i,j):
 h=-np.eye(n)/4
 for x in range(n):
  t=x^((1<<i)|(1<<j))if((x>>i)^(x>>j))&1 else x
  h[t,x]+=.5
 return h
# B center four spins sites0..3; each own ancilla 4..7, choose singlet instead of Bell via ancilla unitary.
I=np.eye(n)
R=sum((I/4-ss(i,i+4))for i in range(4))/4
d=(0,1);o=(2,3)
H=ss(*d)+.8*sum(ss(i,j)for i in d for j in o)
C=3*I+2*sum(ss(i,j)for i,j in combinations(range(4),2))
P=((C-2*I)@(C-6*I)/12)@(ss(*d)+.75*I)@(ss(*o)+.75*I)
M=R-P
U=-.432631487
print('geom',np.linalg.eigvalsh(M)[-1],np.linalg.eigvalsh(M)[0],flush=True)
best=(100,None)
for t in np.geomspace(.01,100,150):
 K=H-.75*I-(.6+t)*R+t*P
 L=np.linalg.eigvalsh(K)[0]
 b=(4*U-L)/(2*t)
 if b<best[0]:best=b,t
print('best signed macro bound',best,'square',best[0]**2)
