from fractions import Fraction as F
from itertools import combinations,permutations,product
from random import Random
import exact_generic as s
def parity(p):return (-1)**sum(a>b for i,a in enumerate(p)for b in p[i+1:])
def det(M):
 n=len(M);return sum(parity(p)*prod(M[i][j]for i,j in enumerate(p))for p in permutations(range(n)))
def prod(xs):
 p=1
 for v in xs:p*=v
 return p
# Generate two rational orthogonal orbital families independent from code under review.
def orbit(n,k,sign):
 A=[[F(i==j)for j in range(n)]for i in range(n)]
 for a,b,c,d in [(0,1,F(3,5),F(4,5)),(1,2,F(5,13),F(12,13)),(0,2,F(7,25),F(24,25))]:
  aa=A[a][:];bb=A[b][:];A[a]=[c*x+sign*d*y for x,y in zip(aa,bb)];A[b]=[-sign*d*x+c*y for x,y in zip(aa,bb)]
 assert all(sum(A[i][a]*A[i][b]for i in range(n))==int(a==b)for a in range(n)for b in range(n))
 C=[[sum(A[i][r]*A[j][r]for r in range(k))for j in range(n)]for i in range(n)]
 w={}
 for t in combinations(range(n),k):w[sum(1<<i for i in t)]=det([[A[i][r]for r in range(k)]for i in t])
 assert sum(v*v for v in w.values())==1
 return C,w
def gact(x,j):
 a=j//2;occ=x>>a&1;f=(-1)**((x&((1<<a)-1)).bit_count());return x^(1<<a),f,(1 if not occ else 3)if j%2 else 0
def gamma_expect(k,w):
 res=[F(0)]*4
 for x,v in w.items():
  y=x;f=1;p=0
  for j in reversed(range(k.bit_length())):
   if k>>j&1:
    y,g,z=gact(y,j);f*=g;p+=z
  res[p%4]+=v*w.get(y,0)*f
 return res[0]-res[2],res[1]-res[3]
n=3;C,w=orbit(n,1,1);D,v=orbit(n,2,-1)
# Global spin-major wavefunction tensor product with fixed per-species number.
W={x|(y<<n):a*b for x,a in w.items()for y,b in v.items()}
for k in range(1<<(4*n)):
 d=k.bit_count();phase=d*(d-1)//2
 re,im=gamma_expect(k,W)
 # multiply global Hermitian phase.
 if phase%4==0:val=(re,im)
 elif phase%4==1:val=(-im,re)
 elif phase%4==2:val=(-re,-im)
 else:val=(im,-re)
 assert val[1]==0
 v0=F(1);m0=0
 for spin,B in enumerate((C,D)):
  a=k>>(2*n*spin)&((1<<(2*n))-1);ev=[i for i in range(n)if a>>(2*i)&1];od=[i for i in range(n)if a>>(2*i+1)&1]
  if len(ev)!=len(od):v0=0;break
  m=len(ev);m0+=m
  Q=[[F(i==j)-2*B[i][j]for j in od]for i in ev]
  sg=(-1)**(sum(i>j for i in ev for j in od)+m*(m-1)//2);v0*=sg*det(Q)
 if v0:
  assert (phase+m0)%2==0;v0*=(-1)**((phase+m0)//2)
 assert val[0]==v0,(k,val,v0)
rng=Random(35)
for n in range(7):
 for _ in range(40):
  M=[[rng.randrange(-5,6)for j in range(n)]for i in range(n)];assert s.detint(M)==det(M)
print('Independent full CAR Fock Wick sign check all 4096 monomials and 280 exact Bareiss determinants PASS')
