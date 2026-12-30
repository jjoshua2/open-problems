from pathlib import Path
from fractions import Fraction as F
import json
z=Path('scatter.log').read_text().splitlines()
assert z[0].split()[:6]==['census','245157','reps','8188064','expanded','261891630']
a=json.load(open('/tmp/ap16_m5_jacobi/moments.json'))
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
for r,(line,src,c) in enumerate(zip(z[4:12],a['ranks'],counts)):
 rank,expanded,orbits,*m=map(int,line.split())
 assert [rank,expanded,orbits]==[r,src['expanded'],src['rows']]==[r,expanded,c//32]
 assert m==list(map(int,src['moments']))

m=list(map(int,z[12].split()[1:]));assert m==list(map(int,a['moments'])) and m[4]==m[9]
print('all 80 rank bilinears and complete orbit census MATCH; qAB=BAq')
g0,g1,g2,h0,h1,h2,s0,s1,s2,cross=m
Q=4194304
def ev(k):
 n=Q*Q*g0+2*Q*k*g1+k*k*g2
 h=Q*Q*h0+2*Q*k*h1+k*k*h2
 s=Q*Q*s0+2*Q*k*s1+k*k*s2
 assert n>0 and n*s>=h*h
 return n,h,s,k
best=None;ties=[]
for k in range(-16384,16385):
 z=ev(k)
 if best is None or z[1]*best[0]<best[1]*z[0]:best=z;ties=[k]
 elif z[1]*best[0]==best[1]*z[0]:
  ties.append(k)
  if (abs(k),k)<(abs(best[3]),best[3]):best=z
assert best[3]==-1581 and ties==[-1581]
def calc(z):
 n,h,s,k=z;return F(h,4*n),F(n*s-h*h,16*n*n)
mu,v=calc(best);parent,pv=calc(ev(0))
prior=json.load(open('/tmp/ap16_m5_residual/optimization.json'))['optimized']
pmean=F(prior['meanExact']);pvar=F(prior['varianceExact'])
def up(a):a*=10**12;return -((-a).numerator//(-a).denominator)
u=up(mu);gain=up(pmean)-u
inc=v/pvar-1
assert (u,gain)==(-22517597625191,62883506)
assert gain<5*10**9 and v>pvar
priorparent=json.load(open('/tmp/ap16_m5_residual/optimization.json'))['parent']
assert (parent,pv)==(F(priorparent['meanExact']),F(priorparent['varianceExact']))
priorM=json.load(open('/tmp/ap16_m5_residual/moments.json'))['moments']
assert [g0,h0,s0]==[int(x) for x in priorM[:3]]
print('grid valid32769 winner',best[3],'ties',ties,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'increase%',float(100*inc))
print('both material gates NONWIN, no lower/pole')
