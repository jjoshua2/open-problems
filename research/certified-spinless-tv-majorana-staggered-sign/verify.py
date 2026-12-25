from fractions import Fraction as F
from math import isqrt,comb
from itertools import product
# Clifford words (phase exponent i^p, bitmask) with exact anticommutation.
def mul(a,b):
 p,x=a;q,y=b
 s=sum((y&((1<<j)-1)).bit_count() for j in range(x.bit_length()) if x>>j&1)
 return ((p+q+2*s)%4,x^y)
def g(i):return (0,1<<i)
def scale(a,p):return ((a[0]+p)%4,a[1])
def theta(a,N):
 p,x=a
 assert x>>N==0
 return (-p%4,x<<N)
def trace(a):
 return ((1,0), (0,1), (-1,0), (0,-1))[a[0]] if a[1]==0 else (0,0)
for N in [4,6,8,64]:
 z=[scale(mul(g(i),g(N+i)),1) for i in range(N)]
 for i,j in product(range(N),repeat=2):
  if i==j:assert mul(z[i],z[j])==(0,0);continue
  A=scale(mul(g(i),g(j)),1)
  assert mul(z[i],z[j])==mul(A,theta(A,N))
  assert mul(A,A)==mul(theta(A,N),theta(A,N))==(0,0)
  # exact pairing, independent of orientation
  assert mul(A,theta(A,N))==mul(theta(A,N),A)
 D1=(N//2, (1<<N)-1);D1=(D1[0]%4,D1[1]);D2=theta(D1,N)
 assert mul(D1,D1)==mul(D2,D2)==(0,0)
 for i in range(N):
  assert mul(D1,z[i])==scale(mul(z[i],D1),2)
  for j in range(N):
   assert mul(D1,mul(z[i],z[j]))==mul(mul(z[i],z[j]),D1)
 print('clifford',N,'all pairs and parity PASS')
# Projection trace factorization by explicit expansion for every possible even X on N=4,6,
# phases 0,1,2,3, both parity signs. Factor 4 times projected normalized trace equals square.
for N in (4,6):
 D1=(N//2%4,(1<<N)-1);D2=theta(D1,N)
 for s in (1,-1):
  for p,x in product(range(4),range(1<<N)):
   if x.bit_count()%2:continue
   X=p,x;Y=theta(X,N);XY=mul(X,Y)
   terms=[(1,XY),(s,mul(D1,XY)),(s,mul(D2,XY)),(1,mul(mul(D1,D2),XY))]
   re=sum(w*trace(t)[0] for w,t in terms);im=sum(w*trace(t)[1] for w,t in terms)
   a=trace(X);b=trace(mul(D1,X))
   assert im==0 and re==(a[0]+s*b[0])**2+(a[1]+s*b[1])**2
 print('projected trace',N,'PASS')
# Verify bipartite torus geometry / translation exactly.
N=64;L=8;sites=list(product(range(L),repeat=2))
ed={(min(i,j),max(i,j)) for i,(x,y) in enumerate(sites) for j in [((x+1)%L)*L+y,x*L+(y+1)%L]}
eta=[(-1)**(x+y) for x,y in sites];trans=[((x+1)%L)*L+y for x,y in sites]
assert len(ed)==128 and all(sum(i in e for e in ed)==4 for i in range(N))
assert all(eta[i]!=eta[j] for i,j in ed) and all(eta[i]!=eta[trans[i]] for i in range(N))
assert {(min(trans[i],trans[j]),max(trans[i],trans[j])) for i,j in ed}==ed
# independent direct 4x4 occupation-basis check of algebraic M^2 and charge variance identity.
for s in range(1<<16):
 za=sum((-1)**(x+y)*(2*(s>>(x*4+y)&1)-1) for x,y in product(range(4),repeat=2) if (x+y)%2==0)
 zb=sum((-1)**(x+y)*(2*(s>>(x*4+y)&1)-1) for x,y in product(range(4),repeat=2) if (x+y)%2==1)
 assert (za+zb)**2==4*za*zb+(2*s.bit_count()-16)**2
print('literal M identity 65536 states PASS')
U={1:-F(285097013,625000000),2:-F(2891613809,10000000000),4:-F(1597047107,10000000000)}
# free kinetic outward lower -0.791053391, valid entire Fock and 32 canonical
q=10**12; a=F(isqrt(2*q*q),q); b=a+F(1,q)
C=[(1,0),(0,F(1,2)),(0,0),(0,-F(1,2)),(-1,0),(0,-F(1,2)),(0,0),(0,F(1,2))]
modes=[]
for i,j in product(range(8),repeat=2):
 x,y=-2*(C[i][0]+C[j][0]),-2*(C[i][1]+C[j][1])
 lo=x+y*(a if y>=0 else b);hi=x+y*(b if y>=0 else a)
 assert lo>=0 or hi<=0
 if hi<0:modes.append(lo)
assert len(modes)==25 and sum(modes)/64>=-F(791053391,10**9)
anchors={1:(0,-F(791053391,10**9)),2:(1,-F(2541499086547,4800000000000)),4:(2,-F(1603097,4800000))}
assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
for V in [1,2,4]:
 k,L0=anchors[V]
 for T in [F(0),F(1,20),F(1,10),F(1,5),F(3,10),F(1,2)]:
  u=U[V]+F(7,10)*T
  Icap=(u-L0)/(V-k)
  c=1-2*Icap
  # diag & all nonnegative pair; sum opposite and half constraint not needed.
  m=max(F(1,N),(1+4*c)/N,8*c/N)
  # compare strong domain wall where applicable, same centered GC mean Nf=N/2.
  old=1-8*Icap
  m=max(m,old)
  assert m<=1
  print('bound',V,str(T),'Icap',str(Icap),'Cnn',str(c),float(c),'M2',str(m),float(m),'domain',float(old))
# old secant chord (valid concavity but too loose) at off-catalog V0.
L1=anchors[2][1];L2=anchors[4][1]
for j in [F(1),F(3,2),F(8,5),F(9,5),F(19,10)]:
 ell=(2-j)*L1+(j-1)*L2
 target=U[2]-(2-j)/8
 gap=target-ell
 assert gap>0
 print('off-catalog chord nonwin',str(j),'need strict',float(target),'chord',float(ell),'gap',float(gap))
