import itertools as it,random
from fractions import Fraction as F
# Spin-major ordering (i_up,j_up,i_dn,j_dn), not author's site-interleaved ordering.
def ann(s,i):
 if not s>>i&1:return None
 return s^(1<<i),(-1)**(s&((1<<i)-1)).bit_count()
def cre(s,i):
 if s>>i&1:return None
 return s|(1<<i),(-1)**(s&((1<<i)-1)).bit_count()
def hop(s,i,j):
 a=ann(s,j)
 if a is None:return None
 b=cre(a[0],i)
 if b is None:return None
 return b[0],a[1]*b[1]
K=[[0]*16 for _ in range(16)];J=[[0]*16 for _ in range(16)];D=[0]*16
for s in range(16):
 D[s]=sum((s>>i)&1 for i in (0,2))-sum((s>>i)&1 for i in (1,3))
 for i,j in ((0,1),(2,3)):
  for a,b,v in ((i,j,1),(j,i,-1)):
   h=hop(s,a,b)
   if h:K[h[0]][s]-=h[1];J[h[0]][s]+=v*h[1]
assert all((D[i]-D[j])*J[i][j]==-2*K[i][j]for i,j in it.product(range(16),repeat=2))
assert all(J[i][j]==-J[j][i]for i,j in it.product(range(16),repeat=2))
R=[[4*int(i==j)+sum(J[i][k]*J[k][j]for k in range(16))for j in range(16)]for i in range(16)]
assert all(R[i][i]>=sum(abs(R[i][j])for j in range(16)if i!=j)for i in range(16))
# all9 pointwise witnesses, exact mismatch and occupancy controls
for n,m in it.product(range(3),repeat=2):
 d=int(n==2)+int(m==2)
 assert n*m>=n+m-1-d and n*m<=n+m
 assert 2*n*m<=n*n+m*m and 4*int(n!=m)>=(n-m)**2 and int(n!=m)>=(n-m)**2-3*d
# field incidence on odd and even tori; literal internal edges x/y separately.
from collections import Counter
for L,M in [(4,4),(5,5),(5,7),(8,10)]:
 cnt=Counter()
 for x,y in it.product(range(L),range(M)):
  for i,j in it.product(range(3),repeat=2):
   for dx,dy in [(1,0),(0,1)]:
    if i+dx<3 and j+dy<3:
     cnt[tuple(sorted((((x+i)%L,(y+j)%M),((x+i+dx)%L,(y+j+dy)%M))))]+=1
 assert len(cnt)==2*L*M and set(cnt.values())=={6}
# Exact 4x4 Fourier with real/imag Gaussian integer phases, distinct random seed; test generic n² too.
rng=random.Random(20261225)
pts=list(it.product(range(4),repeat=2));C4=[1,0,-1,0];S4=[0,-1,0,1]
for case in range(200):
 f={i:rng.randrange(3)for i in pts};n=F(sum(f.values()),16)
 B={}
 for a,b in pts:
  re=sum((f[x,y]-n)*C4[(a*x+b*y)%4]for x,y in pts);im=sum((f[x,y]-n)*S4[(a*x+b*y)%4]for x,y in pts)
  B[a,b]=(re*re+im*im)/256
 assert B[0,0]==0 and all(v<=n*n for v in B.values())
 d=F(sum(x==2 for x in f.values()),16);T=n-n*n+2*d
 c=sum(f[x,y]*(f[(x+1)%4,y]+f[x,(y+1)%4])for x,y in pts)/F(16)
 M=sum((C4[a]+C4[b])*B[a,b]for a,b in pts)
 assert sum(B.values())==T and M==c-2*n*n
 assert B[2,2]<=min(n*n,T,(2*T-M)/4)
 assert sum(B[a,b]for a,b in pts if C4[a]+C4[b]>=1)<=min(T,(2*T+M)/3)
 assert sum(B[a,b]for a,b in pts if C4[a]+C4[b]<=-1)<=min(T,(2*T-M)/3)
print('independent spin-major CAR16, 9 occupations, four NN wrap geometries, DFT200 generic cap/zero q PASS')