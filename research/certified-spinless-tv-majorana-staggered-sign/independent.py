# Independent literal occupation matrices and exact centered symmetry; 4-site even cycle
from fractions import Fraction as F
from itertools import combinations,product
import numpy as np
N=4;D=1<<N;Id=np.eye(D,dtype=np.complex128)
c=[]
for j in range(N):
 A=np.zeros((D,D),dtype=np.complex128)
 for s in range(D):
  if s>>j&1:A[s^(1<<j),s]=(-1)**((s&((1<<j)-1)).bit_count())
 c.append(A)
cd=[a.conj().T for a in c];n=[a@b for a,b in zip(cd,c)]
eta=[1,-1,1,-1];z=[eta[i]*(2*n[i]-Id)for i in range(N)]
a=[c[i]+cd[i] if eta[i]==1 else -1j*(c[i]-cd[i]) for i in range(N)]
b=[-1j*(c[i]-cd[i]) if eta[i]==1 else c[i]+cd[i]for i in range(N)]
for i,j in product(range(N),repeat=2):
 for x,y,k in [(a[i],a[j],i==j),(b[i],b[j],i==j),(a[i],b[j],False)]:assert np.array_equal(x@y+y@x,2*Id*int(k))
 assert np.array_equal(z[i],1j*a[i]@b[i])
 if i!=j:
  assert np.array_equal(z[i]@z[j],(1j*a[i]@a[j])@(-1j*b[i]@b[j]))
# all edge hopping orientation A→B, exact factors
edges=[(0,1),(0,3),(2,1),(2,3)]
K=np.zeros_like(Id);J=np.zeros_like(Id);alt=np.zeros_like(Id)
for i,j in edges:
 k=cd[i]@c[j]+cd[j]@c[i];A=1j*a[i]@a[j];B=-1j*b[i]@b[j]
 assert np.array_equal(2*k,A+B)
 K-=k;J+=z[i]@z[j]
 alt-=((A+B)+2*A@B)
H=K-J
assert np.array_equal(2*H,alt)
# particle-hole matrix U: apply transformed ordered creators to filled vacuum.
U=np.zeros_like(Id)
for s in range(D):
 v=Id[:,-1]
 for i in reversed(range(N)):
  if s>>i&1:v=eta[i]*c[i]@v
 U[:,s]=v
assert np.array_equal(U.conj().T@U,Id)
for i in range(N):assert np.array_equal(U@c[i]@U.conj().T,eta[i]*cd[i])
# Translation T with induced fermionic permutation sign.
T=np.zeros_like(Id)
for s in range(D):
 occ=[(i+1)%N for i in range(N)if s>>i&1];dest=sum(1<<j for j in occ)
 T[dest,s]=(-1)**sum(i>j for k,i in enumerate(occ)for j in occ[k+1:])
for i in range(N):assert np.array_equal(T@c[i]@T.conj().T,c[(i+1)%N])
assert np.array_equal(U@H@U.conj().T,H) and np.array_equal(T@H@T.conj().T,H)
Z=sum(z);h=H-Z;R=T@U
assert np.array_equal(R@h@R.conj().T,h)
assert np.array_equal(R@sum(n)@R.conj().T,N*Id-sum(n))
# equal-parity projectors and arbitrary complex linear combinations, not only monomials.
def matword(xs,mask):
 x=Id.copy()
 for i in range(N):
  if mask>>i&1:x=x@xs[i]
 return x
Delta1=(1j**(N//2))*matword(a,2**N-1);Delta2=((-1j)**(N//2))*matword(b,2**N-1)
assert np.array_equal(Delta1@Delta1,Id) and np.array_equal(Delta2@Delta2,Id)
assert np.array_equal(H@Delta1,Delta1@H) and np.array_equal(H@Delta2,Delta2@H)
even=[m for m in range(1<<N)if m.bit_count()%2==0]
X=sum((k+1+1j*(k%3-1))*matword(a,m)for k,m in enumerate(even));Y=sum((k+1-1j*(k%3-1))*matword(b,m)for k,m in enumerate(even))
for sigma in [1,-1]:
 P=(Id+sigma*Delta1)/2;Q=(Id+sigma*Delta2)/2
 assert np.trace(P@Q@X@Y)/D==(np.trace(P@X)/D)*(np.trace(P@X)/D).conjugate()
 for i,j in combinations(range(N),2):
  assert np.array_equal(z[i]@z[j]@Delta1,Delta1@z[i]@z[j]) and np.array_equal(z[i]@z[j]@Delta2,Delta2@z[i]@z[j])
print("occupation CAR, hopping, PH/translation, equal-parity complex trace PASS")
# Independent exact energy/moment secant arithmetic for all18 rows from literals
U={1:-F(285097013,625000000),2:-F(2891613809,10**10),4:-F(1597047107,10**10)}
L={0:-F(791053391,10**9),1:-F(2541499086547,4800000000000),2:-F(1603097,4800000)}
for V,j in [(1,0),(2,1),(4,2)]:
 for T in [F(0),F(1,20),F(1,10),F(1,5),F(3,10),F(1,2)]:
  # centered energies, independently account constant shift explicitly
  ec=U[V]-F(V,2)+F(7,10)*T;lc=L[j]-F(j,2)
  I=F(1,2)+(ec-lc)/(V-j)
  C=1-2*I;M=max(F(1,64), (1+4*C)/64,8*C/64,1-8*I)
  print(V,T,str(I),str(C),str(M))
