"""Independent exact symbolic Fourier root check (all powers and adjacency eigenvalue sanity)."""
from fractions import Fraction as F
from exact_finite import phase_data,Z
import numpy as np

def check(L):
 ca,cb,sa,sb,P,r=phase_data(L);s=F(0) if L==4 else F(3) if L==6 else F(1,2)
 def add(a,b):return a[0]+b[0],a[1]+b[1]
 def neg(a):return -a[0],-a[1]
 def mul(a,b):return a[0]*b[0]+a[1]*b[1]*s,a[0]*b[1]+a[1]*b[0]
 def cmul(x,y):return add(mul(x[0],y[0]),neg(mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))
 def pair(a,b,i):return F(int(a[i]),P),F(int(b[i]),P)
 one=((F(1),F(0)),(F(0),F(0)));z=pair(ca,cb,1),pair(sa,sb,1);p=one
 for k in range(L):
  assert p==(pair(ca,cb,k),pair(sa,sb,k)),(L,k,p)
  if k:assert p!=one
  p=cmul(p,z)
 assert p==one
 assert F(r*r,Z*Z)<=s<F((r+1)**2,Z*Z)
 # Numerical check of finite adjacency dispersion, independent of solver orbit metadata.
 V=L*L;T=np.zeros((V,V));grid=np.arange(V).reshape(L,L)
 for shifts in [(1,0),(-1,0),(0,1),(0,-1)]:T[np.arange(V),np.roll(grid,shifts,(0,1)).ravel()]=-1
 c=(ca+cb*np.sqrt(float(s)))/P;expected=np.sort((-2*(c[:,None]+c[None,:])).ravel());actual=np.linalg.eigvalsh(T)
 err=float(np.max(abs(expected-actual)));assert err<1e-12
 print('L',L,'all symbolic phase powers exact; root bracket verified; adjacency discrepancy',err)
for L in (4,6,8):check(L)
