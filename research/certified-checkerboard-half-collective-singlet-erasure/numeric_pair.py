import numpy as np
from itertools import combinations
from fractions import Fraction as F
N=7;n=1<<N
def ss4(i,j):
 H=-np.eye(n)
 for s in range(n):
  t=s^((1<<i)|(1<<j))if((s>>i)^(s>>j))&1 else s
  H[t,s]+=2
 return H
HA=sum(ss4(i,j)for i,j in combinations((0,1,2,3),2))
HB=sum(ss4(i,j)for i,j in combinations((0,4,5,6),2))
I=np.eye(n)
P=lambda H: (H+2*I)@(H-6*I)/48
PA,PB=P(HA),P(HB)

U=-.510783873
D=(PA-PB)@(PA-PB);H=(HA+HB)/4
print('norm',np.linalg.eigvalsh(D)[-1]);best=(1e9,None)
for t in np.geomspace(.0001,100,300):
 l=np.linalg.eigvalsh(H-t*D)[0];cap=(4*U-l)/t
 if cap<best[0]:best=cap,t
print(best,'macro cap',best[0]/4)
