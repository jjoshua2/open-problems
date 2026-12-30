from fractions import Fraction as F
import json,math
from pathlib import Path
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()[:6]==['census','20349','reps','1950974','expanded','62355150']
a=json.load(open('/tmp/ap16_center_m4/moments.json'))
masks=[m for m in range(65536) if m.bit_count()==8];counts=[0]*6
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
  f=[1]+[0]*5
  for c in cycs:
   for j in range(c,6):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%32==0 for x in counts)
for r,(line,src,c) in enumerate(zip(z[2:8],a['ranks'],counts)):
 rank,expanded,n,m,s=map(int,line.split())
 assert [rank,expanded,c//32]==[r,src['expanded'],src['rows']]
 assert [n,m,s]==[int(src[k]) for k in ['norm','fourH','sixteenH2']]
N,M,S=map(int,z[8].split()[1:]);assert [N,M,S]==[int(a[k]) for k in ['N','M','S']]
mu=F(M,4*N);v=F(N*S-M*M,16*N*N);assert v>0
T=10**12
up=-((-mu*T).numerator//(-mu*T).denominator)
gain=-22303858429643-up
assert (up,gain)==(-22320289007334,16430577691)
print('all rank moments and Burnside orbit census independently MATCH')
print('NMS',N,M,S,'mean',mu,'variance',v,'U ticks',up,'strict gain ticks',gain,'variance approx',float(v),'no certified lower/pole')
