from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
import numpy as np
E=[F('-3.651094'),F('-3.128420'),F('-1.801939'),F(0),F(2)]
for s in range(5):
 # use spin signs / permutation H4=2P-I, reversed lex basis independent of author bit order
 words=[frozenset(x) for x in combinations(range(8),4-s)][::-1];idx={w:i for i,w in enumerate(words)};n=len(words)
 K=[[-8*int(i==j) for j in range(n)]for i in range(n)]
 for i,w in enumerate(words):
  for a in range(8):
   b=(a+1)%8
   wp=w if (a in w)==(b in w) else w.symmetric_difference([a,b])
   K[idx[wp]][i]+=2
 if s<3:
  # rational Schur complement, not fraction-free Bareiss
  A=[[F(K[i][j])-(4*E[s] if i==j else 0)for j in range(n)]for i in range(n)]
  mn=None
  for j in range(n):
   p=A[j][j];assert p>0;mn=p if mn is None else min(mn,p)
   for i in range(j+1,n):
    if A[i][j]==0:continue
    u=A[i][j]/p
    for k in range(i,n):A[i][k]-=u*A[k][j];A[k][i]=A[i][k]
  print("reordered rational Schur",s,n,float(mn))
 elif s==3:
  G=np.array(K,dtype=int)
  # single defect adjacency from literal sites
  C=np.array([[int(a in w or (a+1)%8 in w) for w in words]for a in range(8)],dtype=int)
  assert np.array_equal(G,2*C.T@C)
 else:assert K==[[8]]
 print("chain exact sector",s,E[s])
# independent graph directional split
V=list(product(range(8),repeat=2))
for axis in [0,1]:
 same=[];cross=[]
 for i,a in enumerate(V):
  for b in V[i+1:]:
   ds=[min((a[j]-b[j])%8,(b[j]-a[j])%8) for j in [0,1]]
   if sorted(ds)==[0,1] or ds==[1,1]:
    (same if (a[axis]-b[axis])%2==0 else cross).append((a,b))
 assert len(same)==64 and len(cross)==192 and all(sum(e[0][axis]==x and e[1][axis]==x for e in same)==8 for x in range(8))
 print("literal metric pairs",axis,len(same),len(cross))
J=F(2,5);k=F(11,20);c=F(9,5);b=min((e-c*s)/8 for s,e in enumerate(E));ell=min(E)/8
U=F(-68146144509619654956211387073418071,134905616589844125847490031682156160);L=F('-0.499018278541')
a0=J/k;d=1-a0;C=F(3,4)*(1+2*J);N=64;kappa=d*c
assert b==F('-0.675242375') and ell==F('-0.45638675')
a=(U-a0*L-d*(b+ell))/kappa;v=F(364278827,10**9);w=v-F(1,10**9)
assert kappa*N*N*(v**3-a*v*v)>5*C and kappa*N*N*(w**3-a*w*w)<=5*C
S=(U-a0*L-2*d*b)/kappa
ind=min(v*v+2*a/N,a/2+2*a/N,F(1,4)+F(1,N))
joint=min(2*ind,(F(1,2)+F(2,N))*S)
assert ind<F(17,64) and joint<F(9,32)
print("exact individual and joint",ind,joint,float(ind),float(joint))
print("PASS independent exact chain PD, direction geometry, per-site secant and strict root")
