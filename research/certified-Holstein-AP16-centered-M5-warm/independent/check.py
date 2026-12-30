from pathlib import Path
from fractions import Fraction as F
import json
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()[:6]==['census','74613','reps','8188064','expanded','261891630']
a=json.load(open('/tmp/ap16_center_m5/moments.json'))
masks=[m for m in range(65536) if m.bit_count()==8];counts=[0]*7
for s in [-1,1]:
 for t in range(16):
  p=[(s*i+t)%16 for i in range(16)]
  fix=sum(sum(((m>>i)&1)<<p[i] for i in range(16))==m for m in masks)
  seen=set();cycs=[]
  for i in range(16):
   if i in seen:continue
   j=i;c=0
   while j not in seen:seen.add(j);c+=1;j=p[j]
   cycs.append(c)
  f=[1]+[0]*6
  for c in cycs:
   for j in range(c,7):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%32==0 for x in counts)
for r,(line,src,c) in enumerate(zip(z[2:9],a['ranks'],counts)):
 rank,expanded,orbits,*m=map(int,line.split())
 assert [rank,expanded,orbits]==[r,src['expanded'],src['rows']]==[r,expanded,c//32]
 assert m==[int(src[k]) for k in ['norm','fourH','sixteenH2']]

N,M,S=map(int,z[9].split()[1:]);assert [N,M,S]==[int(a[k]) for k in ['N','M','S']]
mu=F(M,4*N);v=F(N*S-M*M,16*N*N)
prior=json.load(open('/tmp/ap16_m4_residual/optimization.json'))['optimized']
pv=F(prior['varianceExact']);inc=v/pv-1
def up(a):a*=10**12;return -((-a).numerator//(-a).denominator)
u=up(mu);gain=prior['groundUpperTicks']-u
assert (u,gain)==(-22463283144785,56177399131)
assert gain>=3*10**10 and inc>0
print('all 21 rank moment aggregates and independent Burnside census MATCH')
print('NMS',N,M,S,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance increase',inc,'percent',float(100*inc))
print('Energy PASS variance NONWIN; no pole/lower')
