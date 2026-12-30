from fractions import Fraction as F
import json
from pathlib import Path
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()==['census','296010','representatives','386872','expanded','4604600','peak','1000000000000']
a=json.load(open('/tmp/p6_fp32_m20/moments.json'))
masks=[m for m in range(64) if m.bit_count()==3];counts=[0]*22
for s in [-1,1]:
 for t in range(6):
  p=[(s*i+t)%6 for i in range(6)]
  fix=sum(sum(((m>>i)&1)<<p[i] for i in range(6))==m for m in masks)
  seen=set();cycs=[]
  for i in range(6):
   if i in seen:continue
   c=0;j=i
   while j not in seen:seen.add(j);c+=1;j=p[j]
   cycs.append(c)
  f=[1]+[0]*21
  for c in cycs:
   for j in range(c,22):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%12==0 for x in counts)
for r,(line,src,c) in enumerate(zip(z[1:23],a['ranks'],counts)):
    rank,expanded,n,m,s=map(int,line.split())
    assert [rank,expanded,c//12]==[r,src['expanded'],src['rows']]
    assert [n,m,s]==[int(src[k]) for k in ['norm','eightH','sixtyfourH2']]
N,M,S=map(int,z[23].split()[1:]);assert [N,M,S]==[int(a[k]) for k in ['N','M','S']]
mu=F(M,8*N);v=F(N*S-M*M,64*N*N);beta=F(-42,5);assert v>0 and mu<beta
L=mu-v/(beta-mu)
D=10**12
def down(a):a*=D;return a.numerator//a.denominator
lo,hi=down(L),-down(-mu)
assert (lo,hi)==(-8584423625567,-8584423625423)
print('all 22 rank exact moments and Burnside census MATCH')
print('NMS',N,M,S,'mean',mu,'variance',v,'exact lower',L,'ground ticks',lo,hi,'width ticks',hi-lo)
# rational check unique IEEE binary32 rounding cell
import struct
f=F(struct.unpack('f',struct.pack('f',float(mu)))[0]);step=F(1,2**20)
assert f-step/2<F(lo,D)<F(hi,D)<f+step/2
print('unique binary32',f,float(f),'midpoint cell',f-step/2,f+step/2)
