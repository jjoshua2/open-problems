"""Independent exact determinant and direct Fock checks for bilinear variant."""
from certify_bilinear import mul,triple,B,tables
import numpy as np,random,itertools
from fractions import Fraction as F
from upper import inv
rng=random.Random(1942)
for scale in [B+32,256*(B+32)]:
 a=np.array([rng.randint(-scale,scale) for i in range(10000)],dtype=np.int64);b=np.array([rng.randint(-B-32,B+32) for i in range(10000)],dtype=np.int64)
 assert all(int(c)==int(x)*int(y)//B for x,y,c in zip(a,b,mul(a,b)))
# Embed a compact 4-site Slater in 64-mode space. Independent explicit 2-electron amplitudes.
A=[[1,1],[2,-1],[1,0],[0,2]];G=[[sum(row[j]*row[l] for row in A) for l in range(2)] for j in range(2)];I=inv(G)
P=[[sum(A[i][j]*I[j][l]*A[h][l] for j in range(2) for l in range(2)) for h in range(4)] for i in range(4)]
Q=np.zeros((64,64),dtype=np.int64);Q[:4,:4]=[[v.numerator*B//v.denominator for v in r] for r in P]
ops=[None]+list(itertools.product(range(4),repeat=2));N,K,Z=tables(Q,ops)
bs=[sum(1<<i for i in b) for b in itertools.combinations(range(4),2)];base={b:A[i][0]*A[j][1]-A[j][0]*A[i][1] for b,(i,j) in zip(bs,itertools.combinations(range(4),2))};norm=sum(a*a for a in base.values())
def apply(v,o):
 if o is None:return v.copy()
 i,j=o;out={b:0 for b in bs}
 for b,x in v.items():
  if not (b>>j&1):continue
  q=b^(1<<j);s=(-1)**((b&((1<<j)-1)).bit_count());
  if q>>i&1:continue
  s*=(-1)**((q&((1<<i)-1)).bit_count());out[q^(1<<i)]+=s*x
 return out
vec=[apply(base,o) for o in ops]
def dot(a,b):return F(sum(a[k]*b[k] for k in bs),norm)
for i,a in enumerate(vec):
 for j,b in enumerate(vec):
  assert abs(F(int(N[i,j]),B)-dot(a,b))<=F(32,B)
  for k in range(4):assert abs(F(int(Z[i,j,k]),B)-dot(a,apply(b,(k,k))))<=F(32,B)
  # 64-site torus nearest neighbors among first four modes are (0,1),(1,2),(2,3).
  ref=-sum(dot(a,apply(b,o)) for k in range(3) for o in [(k,k+1),(k+1,k)])
  assert abs(F(int(K[i,j]),B)-ref)<=F(256*32,B)
print('Fixed multiply exact for all 20000 signed test pairs; all 289 direct bilinear overlaps, interaction and kinetic checks pass.')
