from fractions import Fraction as F
import numpy as np
from exact_finite import phase_data,Z,orig
# Exact algebra: [1, a=sqrt5,b=sqrt(10-2sqrt5),c=sqrt(10+2sqrt5)].
# Positive roots satisfy ab=2c-b, ac=2b+c, bc=4a (square both sides).
Q=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
T={(i,0):Q[i] for i in range(4)}
T.update({(1,1):(5,0,0,0),(2,1):(0,0,-1,2),(3,1):(0,0,2,1),(2,2):(10,-2,0,0),(3,2):(0,4,0,0),(3,3):(10,2,0,0)})
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):return tuple(sum(a[i]*b[j]*T[max(i,j),min(i,j)][k] for i in range(4) for j in range(4)) for k in range(4))
def cmul(x,y):return add(mul(x[0],y[0]),neg(mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))
C,S,P,roots=phase_data(10)
p=(Q[0],(0,0,0,0));one=p
pair=lambda i:(tuple(F(int(x),P) for x in C[:,i]),tuple(F(int(x),P) for x in S[:,i]))
for k in range(10):
 assert p==pair(k),(k,p,pair(k))
 if k:assert p!=one
 p=cmul(p,pair(1))
assert p==one
# First-quadrant selected primitive tenth root with positive cos,sin and cos>1/2.
a,b,c=roots
assert a[0]>2*Z and b[0]>2*Z and c[0]>3*Z
assert (Z+a[0])>2*Z
# independent real hopping spectrum and complete phase powers' numerical comparison.
for L in (4,6,8,10,12):
 C,S,P,roots=phase_data(L);v=np.array([1.]+[(l+h)/(2*Z) for l,h in roots])
 c=v@C/P;s=v@S/P
 err=max(abs(c-np.cos(2*np.pi*np.arange(L)/L)).max(),abs(s-np.sin(2*np.pi*np.arange(L)/L)).max());assert err<1e-13
 E=np.sort((-2*(c[:,None]+c[None,:])).ravel());H=np.linalg.eigvalsh(orig.hopping(L));assert max(abs(E-H))<1e-12
 print(L,'phase comparison',err,'spectrum max error',max(abs(E-H)),flush=True)
print('L10 symbolic all ten powers passed, primitive positive quadrant, interval widths',[(h-l) for l,h in phase_data(10)[3]])

# Exact original field controls through the NEW phase wrapper.
for L,rr in [(4,F(0)),(6,F(3)),(8,F(1,2)),(12,F(3))]:
 C,S,P,roots=phase_data(L)
 def add(a,b):return tuple(x+y for x,y in zip(a,b))
 def neg(a):return tuple(-x for x in a)
 def mul(a,b):return a[0]*b[0]+a[1]*b[1]*rr,a[0]*b[1]+a[1]*b[0]
 one=((F(1),F(0)),(F(0),F(0)));p=one
 pair=lambda i:(tuple(F(int(x),P) for x in C[:,i]),tuple(F(int(x),P) for x in S[:,i]))
 for k in range(L):
  assert p==pair(k)
  if k:assert p!=one
  p=cmul(p,pair(1))
 assert p==one
 l,h=roots[0];assert F(l*l,Z*Z)<=rr<=F(h*h,Z*Z)
 print('old L',L,'all exact symbolic phase powers and root intervals passed')
