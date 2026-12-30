from pathlib import Path
from fractions import Fraction as F
import json
z=Path('audit.log').read_text().splitlines()
def line(p):return next(l.split() for l in z if l.startswith(p+' '))
a=json.load(open('/tmp/ap16_full_rank7/moments.json'))
b=line('B');ab=line('AB')
assert b[3]==a['B5sha'] and ab[2]==a['AB5sha']
# Compare inherited independently certified sparse correction rank norms and parent Q from independently hashed prior B5/AB5.
corr=json.load(open('/tmp/ap16_m6_selected/correction.json'))
for row,src in zip((l.split() for l in z if l.startswith('AD ')),corr['ranks']):
 _,r,n,e,ss=row;assert [int(r),int(n),int(e),int(ss)]==[src['rank'],src['rows'],src['expanded'],int(src['moments'][5])]
p=Path('/tmp/ap16_m6_selected_peer/check.log').read_text().splitlines()[1].split();i=p.index('corrected');N0,M0,S0=map(int,p[i+2:i+5])
full5=Path('/tmp/ap16_full_rank5_peer/audit.log').read_text()
g1,g2,h1,h2,s1,s2,cross=map(int,next(l for l in full5.splitlines() if l.startswith('moments ')).split()[1:]);assert h1==cross
D=65536;k5=-1177
N=D*D*N0+2*D*k5*g1+k5*k5*g2;M=D*D*M0+2*D*k5*h1+k5*k5*h2;S=D*D*S0+2*D*k5*s1+k5*k5*s2
p7=json.load(open('/tmp/ap16_full_rank7/parent-exact.json'));assert [N,M,S]==[int(p7[k]) for k in ['N','M','S']]
b7=line('B7');assert [int(b7[1]),int(b7[2]),int(b7[3]),int(b7[4]),b7[5]]==[68596440,2194901280,a['B7nonzero'],int(a['maxB7']),a['B7sha']]
assert list(map(int,b7[6:10]))==[int(a[k]) for k in ['rawRank7','totalParentResidual','roundingError','roundingWeight']]
# Independently reconstruct retrospective rank7 residual raw weight from prior audited rank7 A² and sparse overlap.
prev=Path('/tmp/ap16_m5_residual_peer/scatter.log').read_text().splitlines()
r7=next(l.split() for l in prev if l.startswith('7 '))
m4_7=int(r7[7])
priorSparse=Path('/tmp/ap16_m6_selected_peer/audit.log').read_text().splitlines()
r7corr=next(l.split() for l in priorSparse if l.startswith('7 '))
d2,dap,qad,dad,apad,ad2=map(int,r7corr[3:])
A2=8*1086**2*m4_7+2*apad+ad2
raw_retro=D*D*(N*N*A2-2*N*M*(dap+dad)+M*M*d2)
assert raw_retro==int(b7[6])
assert int(b7[7])==N*N*S-N*M*M
assert int(line('AB7')[1])==int(a['maxAB7'])
last=z.index('AB7 '+a['maxAB7'])
for row,src in zip(z[last+1:last+4],a['ranks']):
 r,n,e,*ms=map(int,row.split());assert [r,n,e]==[src['rank'],src['rows'],src['expanded']];assert ms==list(map(int,src['moments']))
# independent Burnside for rank8 census and rank6/7
masks=[m for m in range(65536) if m.bit_count()==8];counts=[0]*9
for s in [-1,1]:
 for t in range(16):
  p=[(s*i+t)%16 for i in range(16)];fix=sum(sum(((m>>i)&1)<<p[i] for i in range(16))==m for m in masks)
  seen=set();cycs=[]
  for i in range(16):
   if i in seen:continue
   j=i;c=0
   while j not in seen:seen.add(j);c+=1;j=p[j]
   cycs.append(c)
  f=[1]+[0]*8
  for c in cycs:
   for j in range(c,9):f[j]+=f[j-c]
  counts=[u+fix*v for u,v in zip(counts,f)]
assert all(x%32==0 for x in counts)
assert [counts[r]//32 for r in [6,7,8]]==[s['rows'] for s in a['ranks']]
ms=list(map(int,line('rank7moments')[1:]));assert ms==list(map(int,a['moments']));g1,g2,h1,h2,s1,s2,cross=ms;assert h1==cross and [g1,g2,h1]==list(map(int,b7[10:]))
def ev(k):
 n=N+2*k*g1+k*k*g2;h=M+2*k*h1+k*k*h2;s=S+2*k*s1+k*k*s2
 assert n>0 and n*s>=h*h;return n,h,s,k
best=None;ties=[]
for k in range(-16384,16385):
 r=ev(k)
 if best is None or r[1]*best[0]<best[1]*r[0]:best=r;ties=[k]
 elif r[1]*best[0]==best[1]*r[0]:
  ties.append(k)
  if (abs(k),k)<(abs(best[3]),best[3]):best=r
assert best[3]==-947 and ties==[-947]
n,h,s,k=best;mu=F(h,4*n);v=F(n*s-h*h,16*n*n);pv=F(N*S-M*M,16*N*N);red=1-v/pv
def up(x):x*=10**12;return -((-x).numerator//(-x).denominator)
u=up(mu);gain=up(F(M,4*N))-u
assert (u,gain)==(-22541861316752,11290306996);assert gain>=10**10 and 0<red<F(1,4)
print('complete B5/AB5 and B7 canonical hashes, all8-domain census and sparse overlap norms, exact parent and all21 bilinears match.')
print('unique grid',k,'mean',mu,'variance',v,'U ticks',u,'gain ticks',gain,'variance reduction%',float(red*100),'primary gates PASS, 25% stretch NONWIN.')
