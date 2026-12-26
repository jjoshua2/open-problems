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
H=ha+hb;A=pa+pb;e,v=np.linalg.eigh(A);K=v[:,e<1e-8]
print('rank',sum(e>1e-8),'eig A',Counter(np.round(e,10)))
q=np.linalg.eigvalsh(K.T@H@K);print('restricted',np.min(q),Counter(np.round(q,8)))
U=-.432631487
def free(H,C,d,T):
 m=H.min();return m/C-T/d*np.log(np.exp(-d*(H-m)/(C*T)).sum())
E1=np.linalg.eigvalsh(ha+100*pa) # duplicate spectators factor 8, divide multiplicities
# use exact local levels from angular pair j_d,j_o
single=[]
for jd in (0,1):
 for jo in (0,1):
  for f in range(abs(jd-jo),jd+jo+1):
   E=.8/2*(f*(f+1)-jd*(jd+1)-jo*(jo+1))+.5*(jd*(jd+1)-1.5)
   if (jd,jo,f)!=(1,1,0):single.extend([E]*(2*f+1))
single=np.array(single)

for T in (.01,.05,.1,.12,.13,.14,.15,.155,.16,.165,.17,.175,.18,.185,.19,.2):
 agrid=np.geomspace(.03,300,200)
 b1=(0,0);b2=(0,0)
 for a in agrid:
  s2=2*(free(np.linalg.eigvalsh(H+a*A),4,7,T)-U)/a
  # compute single partition (target one rank1 E=-1.35)
  s1=2*(free(np.r_[single,-1.35+a],2,4,T)-U)/a
  b1=max(b1,(s1,a));b2=max(b2,(s2,a))
 print(T,'single',b1,'pair',b2,'ceil',free(single,2,4,T),free(q,4,7,T),flush=True)
