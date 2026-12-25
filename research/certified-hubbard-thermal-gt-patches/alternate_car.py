from itertools import combinations
from fractions import Fraction as F
import sympy as s
import plaque_primitives as pp
# alternate spin-major bitstring; hops sign depends only occupied between endpoints
for u in [2,4,8,12]:
 for t in [1,2]:
  for n in range(5):
   for m in range(5):
    masks=[sum(1<<a for a in p)+sum(1<<(4+b) for b in q)for p in combinations(range(4),n)for q in combinations(range(4),m)]
    ix={p:i for i,p in enumerate(masks)}
    A=s.zeros(len(masks))
    for i,p in enumerate(masks):
     A[i,i]=u*(p&(p>>4)&15).bit_count()-s.Rational(u*(n+m),2)
     for a,b in [(0,1),(0,2),(1,3),(2,3)]:
      for sp in [0,4]:
       x,y=a+sp,b+sp
       if (p>>x&1)!=(p>>y&1):
        between=((1<<y)-1)^((1<<(x+1))-1)
        A[ix[p^(1<<x)^(1<<y)],i]=-t*(-1)**((p&between).bit_count())
    assert A==A.T
    assert A.charpoly().all_coeffs()==pp.H(4,n,m,u,t).charpoly().all_coeffs()
print("PASS alternate spin-major 200 exact sector characteristic polynomials")
from intervals import PI
assert (F(81056947,50000000) >= 16/PI.lower()**2)
print("PASS free floor rounding")
