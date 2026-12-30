from pathlib import Path
from fractions import Fraction as F
import json
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()[:6]==['census','245157','reps','8188064','expanded','261891630']
a=json.load(open('/tmp/ap16_m5_residual/moments.json'))
masks=[m for m in range(65536) if m.bit_count()==8];counts=[0]*8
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
  f=[1]+[0]*7
  for c in cycs:
   for j in range(c,8):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%32==0 for x in counts)
for r,(line,src,c) in enumerate(zip(z[3:11],a['ranks'],counts)):
 rank,expanded,orbits,*m=map(int,line.split())
 assert [rank,expanded,orbits]==[r,src['expanded'],src['rows']]==[r,expanded,c//32]
 assert m==list(map(int,src['moments']))
m0,m1,m2,m3,m4,cross=map(int,z[11].split()[1:])
assert [m0,m1,m2,m3,m4,cross]==list(map(int,a['moments'])) and cross==m2
print('all 48 rank moment sums and complete orbit census MATCH')
def ev(k):
    x=65536+90*k;y=k
    n=x*x*m0+2*x*y*m1+y*y*m2
    h=x*x*m1+2*x*y*m2+y*y*m3
    s=x*x*m2+2*x*y*m3+y*y*m4
    assert n>0 and n*s>=h*h
    return n,h,s,k
best=None;ties=[]
for k in range(-16384,16385):
 z=ev(k)
 if best is None or z[1]*best[0]<best[1]*z[0]:best=z;ties=[k]
 elif z[1]*best[0]==best[1]*z[0]:
  ties.append(k)
  if (abs(k),k)<(abs(best[3]),best[3]):best=z
assert best[3]==-1086 and ties==[-1086]
def calc(z):
 n,h,s,k=z
 return F(h,4*n),F(n*s-h*h,16*n*n)
mu,v=calc(best);pm,pv=calc(ev(0))
R=1-v/pv
def up(a):a*=10**12;return -((-a).numerator//(-a).denominator)
u=up(mu);gain=up(pm)-u
assert u==-22517534741685 and gain==54251596900
assert gain>=2*10**10 and R>=F(1,4)
print('grid winner',best[3],'ties',ties,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance reduction',R,'percentage',float(100*R))
prior=F(json.load(open('/tmp/ap16_m4_residual/optimization.json'))['optimized']['varianceExact']);assert v<prior; print('author prelocked energy, variance and previous best variance gates PASS; no lower or pole')
