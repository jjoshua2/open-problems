"""Independent two-site spinful Fock check of local Gaussian warm-start formula.
The initializer is numerical only; proof does not depend on it."""
import numpy as np,itertools,math
D=16;V=2
rot=np.array([[.6,-.8],[.8,.6]])
R=np.zeros((4,4));R[:2,:2]=rot;R[2:,2:]=rot
occ=np.array([.75,.25,.75,.25]);gamma=(rot*occ[:2])@rot.T
rho=np.zeros((D,D))
for b in range(D):
 j=[k for k in range(4) if b>>k&1];prob=np.prod([occ[k] if k in j else 1-occ[k] for k in range(4)])
 a=np.zeros(D)
 for i in itertools.combinations(range(4),len(j)):
  bit=sum(1<<k for k in i);a[bit]=np.linalg.det(R[np.ix_(i,j)]) if i else 1.
 rho+=prob*np.outer(a,a)
assert abs(np.trace(rho)-1)<1e-14
def apply(b,q,dag):
 o=b>>q&1
 if o==dag:return b,0
 return b^(1<<q),(-1)**((b&((1<<q)-1)).bit_count())
def exact(I,J):
 val=0.
 for ss in itertools.product(range(2),repeat=len(I)):
  st=[(j+s*V,0) for j,s in zip(J,ss)]+[(i+s*V,1) for i,s in zip(I[::-1],ss[::-1])]
  for b in range(D):
   a=b;sg=1
   for q,d in st:
    a,f=apply(a,q,d);sg*=f
    if not sg:break
   val+=sg*rho[b,a]
 return val
def cycles(p):
 seen=set();n=0
 for j in range(len(p)):
  if j in seen:continue
  n+=1
  while j not in seen:seen.add(j);j=p[j]
 return n
def wick(I,J):
 n=len(I);return sum((-1)**(n-cycles(p))*2**cycles(p)*math.prod(gamma[I[k],J[p[k]]] for k in range(n)) for p in itertools.permutations(range(n)))
worst=0;count=0
for n in (1,2,3):
 for I in itertools.product(range(V),repeat=n):
  for J in itertools.product(range(V),repeat=n):
   err=abs(exact(I,J)-wick(I,J));worst=max(worst,err);count+=1
assert worst<1e-13,worst
print('Gaussian local numerical initializer Fock check:',count,'cases, max absolute discrepancy',worst)
