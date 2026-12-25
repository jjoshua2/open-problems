from fractions import Fraction as F
import itertools as it,random
for b in it.product((0,1),repeat=4):
 z=[2*v-1 for v in b];eta=[1,-1,-1,1]
 edge=[(0,1),(0,2),(1,3),(2,3)]
 diag=[(0,3),(1,2)]
 P=int(z[0]==z[3]==-z[1]==-z[2])
 U=int(len(set(b))==1)
 prod=z[0]*z[1]*z[2]*z[3]
 assert F(1-sum(z[i]*z[j]for i,j in edge)+sum(z[i]*z[j]for i,j in diag)+prod,8)==P
 m=sum(b[i]==b[j]for i,j in edge)
 assert m in (0,2,4) and P==int(m==0) and U==int(m==4)
 assert P+F(m,2)==1+U and 1-F(m,2)<=P<=1-F(m,4)
# 16-state literal spinless CAR, 4-cycle K norm <=2 and P K P=0.
def zero(n):return [[0]*n for _ in range(n)]
K=zero(16);P=[]
def act(s,i,j):
 if not(s>>j&1)or s>>i&1:return None
 q=(-1)**((s&((1<<j)-1)).bit_count());s^=1<<j
 q*=(-1)**((s&((1<<i)-1)).bit_count());return s^1<<i,q
for s in range(16):
 P.append(int(s in (6,9))) # local checker states bits 1001/0110
 for i,j in [(0,1),(1,3),(2,3),(0,2)]:
  for a,b in ((i,j),(j,i)):
   t=act(s,a,b)
   if t:K[t[0]][s]-=t[1]
assert K==list(map(list,zip(*K)))
assert all(P[i]*K[i][j]*P[j]==0 for i,j in it.product(range(16),repeat=2))
B=[[4*(i==j)-sum(K[i][k]*K[k][j]for k in range(16))for j in range(16)]for i in range(16)]
assert all(B[i][i]>=sum(abs(B[i][j])for j in range(16)if j!=i)for i in range(16))
# Literal 8x8 occupation patterns at fixed Ne=32; normalization counts.
rng=random.Random(56);L=8;N=L*L;sites=list(it.product(range(L),repeat=2))
E={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L))))for x,y in sites for dx,dy in [(1,0),(0,1)]}
assert len(E)==2*N
for case in range(200):
 occ=set(rng.sample(sites,N//2));C=F(sum(i in occ and j in occ for i,j in E),N);m=sum((i in occ)==(j in occ) for i,j in E);assert m==2*N*C
 P=F(sum(int((x,y)in occ)==int(((x+1)%L,(y+1)%L)in occ)!=int(((x+1)%L,y)in occ)==int((x,(y+1)%L)in occ) for x,y in sites),N)
 U=F(sum(len({(x,y)in occ,((x+1)%L,y)in occ,(x,(y+1)%L)in occ,((x+1)%L,(y+1)%L)in occ})==1 for x,y in sites),N)
 assert 1-2*C<=P<=1-C and P+2*C==1+U
print('All16 plaquette occupations and projected-field identity, 16-state literal spinless CAR K norm<=2/P K P=0, 200 exact half-filled 8x8 normalization checks PASS')
