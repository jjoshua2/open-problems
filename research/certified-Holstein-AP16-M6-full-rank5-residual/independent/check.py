import json
from fractions import Fraction as F
from pathlib import Path
z=Path('audit.log').read_text().splitlines()
a=json.load(open('/tmp/ap16_full_rank5/moments.json'))
b=z[4].split();assert b[0]=='B'
assert [int(b[1]),int(b[2]),b[3]]==[a['Bnonzero'],int(a['maxB']),a['Bsha']]
assert list(map(int,b[4:8]))==[int(a[k]) for k in ['rawRank5ResidualWeight','totalParentResidualWeight','roundingErrorWeight','roundingWeight']]
ab=z[5].split();assert ab[0]=='AB' and [int(ab[1]),ab[2]]==[int(a['maxAB']),a['ABsha']]
for line,src in zip(z[6:9],a['ranks']):
 r,n,e,*m=map(int,line.split());assert [r,n,e]==[src['rank'],src['rows'],src['expanded']];assert m==list(map(int,src['moments']))
m=list(map(int,z[9].split()[1:]));assert m==list(map(int,a['moments']))
g1,g2,h1,h2,s1,s2,cross=m;assert h1==cross and [g1,g2,h1]==list(map(int,b[8:]))
peer=Path('/tmp/ap16_m6_selected_peer/check.log').read_text().splitlines()[1].split()
i=peer.index('corrected');N,M,S=map(int,peer[i+2:i+5])
p=json.load(open('/tmp/ap16_full_rank5/parent-exact.json'));assert [N,M,S]==[int(p[k]) for k in ['N8','M8','S8']]
def ev(k):
 n=65536**2*N+2*65536*k*g1+k*k*g2
 h=65536**2*M+2*65536*k*h1+k*k*h2
 s=65536**2*S+2*65536*k*s1+k*k*s2
 assert n>0 and n*s>=h*h
 return n,h,s,k
best=None;ties=[]
for k in range(-16384,16385):
 r=ev(k)
 if best is None or r[1]*best[0]<best[1]*r[0]:best=r;ties=[k]
 elif r[1]*best[0]==best[1]*r[0]:
  ties.append(k)
  if (abs(k),k)<(abs(best[3]),best[3]):best=r
assert best[3]==-1177 and ties==[-1177]
n,h,s,k=best;mu=F(h,4*n);v=F(n*s-h*h,16*n*n)
pvar=F(N*S-M*M,16*N*N);red=1-v/pvar
def up(x):x*=10**12;return -((-x).numerator//(-x).denominator)
u=up(mu);gain=up(F(M,4*N))-u
assert (u,gain)==(-22530571009756,12219779492)
assert gain>=5*10**9 and 0<red<F(1,4)
print('complete B and AB canonical hashes, rounding guards, all 21 bilinears and generation/adjoint identities independently match.')
print('unique grid k',k,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance reduction%',float(red*100),'primary gates PASS 25% NONWIN')
