import itertools as it
from fractions import Fraction as F
import random
def zero(n):return [[0]*n for _ in range(n)]
def mul(A,B):return [[sum(a*b for a,b in zip(r,c))for c in zip(*B)]for r in A]
def add(A,B,k=1):return [[a+k*b for a,b in zip(r,s)]for r,s in zip(A,B)]
def act(s,i,j):
 if not(s>>j&1)or s>>i&1:return None
 sign=(-1)**((s&((1<<j)-1)).bit_count());s^=1<<j
 sign*=(-1)**((s&((1<<i)-1)).bit_count());return s^1<<i,sign
K=zero(16);J=zero(16);D=zero(16)
for s in range(16):
 D[s][s]=(s&3).bit_count()-(s>>2).bit_count()
 for spin in range(2):
  for i,j,v in [(spin,2+spin,1),(2+spin,spin,-1)]:
   a=act(s,i,j)
   if a:
    r,sg=a;K[r][s]-=sg;J[r][s]+=v*sg
assert add(mul(D,J),mul(J,D),-1)==[[-2*v for v in r]for r in K]
assert all(J[i][j]==-J[j][i]for i,j in it.product(range(16),repeat=2))
B=mul(J,J)
for i in range(16):B[i][i]+=4
assert B==list(map(list,zip(*B))) and all(B[i][i]>=sum(abs(B[i][j])for j in range(16)if i!=j)for i in range(16))
for ni,nj in it.product(range(3),repeat=2):
 di=int(ni==2);dj=int(nj==2)
 assert ni*nj>=ni+nj-1-di-dj
 assert (ni-nj)**2<=4*int(ni!=nj)
 assert int(ni!=nj)>=(ni-nj)**2-3*(di+dj)
 assert ni*nj<=ni+nj and 2*ni*nj<=ni*ni+nj*nj
# For integer occupations on L=4 torus exact Gaussian-integer DFT (quarter-turn phases).
def phase(j):return [(1,0),(0,-1),(-1,0),(0,1)][j%4]
N=16;sites=list(it.product(range(4),repeat=2));w=[1,0,-1,0];rng=random.Random(33)
for case in range(200):
 occ=[rng.randrange(3)for _ in sites];n=F(sum(occ),N);x=[F(v)-n for v in occ]
 S={}
 for a,b in sites:
  c=sum(v*phase(a*i+b*j)[0]for v,(i,j)in zip(x,sites));s=sum(v*phase(a*i+b*j)[1]for v,(i,j)in zip(x,sites));S[a,b]=(c*c+s*s)/N**2
 T=sum(v*v for v in x)/N;C=sum(F(occ[4*i+j]*(occ[4*((i+1)%4)+j]+occ[4*i+(j+1)%4]))for i,j in sites)/N
 M1=sum((w[a]+w[b])*v for (a,b),v in S.items())
 assert sum(S.values())==T and M1==C-2*n*n and S[0,0]==0
 assert S[2,2]<=(2*T-M1)/4
 assert sum(v for (a,b),v in S.items()if w[a]+w[b]>=1)<=(2*T+M1)/3
 assert sum(v for (a,b),v in S.items()if w[a]+w[b]<=-1)<=(2*T-M1)/3
 diff=sum(F((occ[4*i+j]-occ[4*((i+1)%4)+j])**2+(occ[4*i+j]-occ[4*i+(j+1)%4])**2)for i,j in sites)/(2*N)
 d=F(sum(v==2 for v in occ),N);assert diff==2*(n+2*d)-C
print('exact local 16 CAR, current norm²<=4 via DD, occupation pointwise all9; exact DFT 200 configurations and three Fourier spectral mass inequalities PASS')
