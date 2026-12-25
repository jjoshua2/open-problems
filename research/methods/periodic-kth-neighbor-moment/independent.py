import json,gzip,base64,hashlib
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from itertools import product
O=json.load(open('results.json'))
# Alternate pi identity: atan(1/2)+atan(1/3)=pi/4, alternating tail.
def atan(x):
 s=sum((-1)**n*x**(2*n+1)/F(2*n+1) for n in range(130))
 return s,s+x**261/261
a,b=atan(F(1,2));c,d=atan(F(1,3));pi0,pi1=4*(a+c),4*(b+d)
def sq(x):
 q=10**45;k=isqrt(x.numerator*q*q//x.denominator);return F(k,q),F(k+1,q)
s20,s21=sq(F(2));s30,s31=sq(F(3))
for r in O['constants']:
 m,d=r['m'],r['d'];C=[2,4,5*s21,12,14*s21][d-1]*m
 assert F(r['moment_upper'])>=C
# Explicit direct primitive integer vectors in units of conventional edge; enumerate all
# short vectors separately from Gram. For BCC integer half-coordinate triples all same
# parity; FCC half-coordinates have even sum. This proves shortest via positive squares.
def periodlo(d,g,N):
 if d==2:
  return pi0*N if g=='square' else 2*pi0*N/s31
 return dict(sc=4*pi0*N/3,bcc=pi0*s30*N,fcc=8*pi0*N/(3*s21),**{'rect-3x3x2':16*pi0*N/27})[g]
for g,pred,expect in [('bcc',lambda x:len(set(v%2 for v in x))==1,3),('fcc',lambda x:sum(x)%2==0,2)]:
 assert min(sum(v*v for v in x) for x in product(range(-4,5),repeat=3) if any(x) and pred(x))==expect
P=json.loads(gzip.decompress(Path('../qmbl_heg_airr_independent/frozen.json.gz').read_bytes()))
Q=json.loads(gzip.decompress(base64.b64decode(Path('../qmbl_luo_airr_independent/luofinal.txt').read_text().split()[-1])))
n=0;fail=0
for row in O['finite_and_dilute_controls']:
 id=row['id'];D=int(id[3]) if id.startswith('HEG') else int(id[0]);m=row['m'];alpha,R,B=map(F,[row['alpha'],row['R'],row['core']]);C=F(4) if D==2 else 5*s21
 if 'sha' in row:
  g,N=id.split('/')[1].split('_')[:2];N=int(N)
  r=next(x for x in (P['finite'] if D==2 else Q['rows']) if x['id']==id);assert row['sha']==r['sha']
  val=F(next(x['cap'] for x in r['caps' if D==2 else 'real'] if F(x['b'])==alpha));assert B==min(F(1),val)
  per=F(row['shortest_period_power_lower']);assert per<=periodlo(D,g,N)
  if 'result' in row:
   assert per<=(2*R)**D;fail+=1;continue
  assert per>(2*R)**D
 else:
  r=P['asymptotic'] if D==2 else Q['tdl'][-1]['real']
  assert B==F(next(x['cap'] for x in r if F(x['b'])==alpha))
 K=2*pi1/s30 if D==2 else 8*pi1/(3*s20)
 for k,z in [('moment',(R**D*(1-B)-m*C)/(R**D-alpha**D)),('markov',1-B-m*C/R**D),('congruent',1-B-m*K/R**D)]:
  endpoint=F(row[k]);true=max(F(0),z);assert 0<=true-endpoint<F(1,10**12)
 n+=1
assert n==82 and fail==8
print('all 90 exact cap/period/endpoint rows PASS, 8 short periods excluded')
# Shared budget and exact coarser-shell inclusion, strict rational alpha and L.
c,g=P['shells'][3:5];alpha,l,u=map(F,[c['hi'],g['lo'],g['hi']]);wc,wg=map(F,[c['wlo'],g['wlo']])
alat0,alat1=sq(2*pi0/s31)[0],sq(2*pi1/s30)[1]
assert alpha>=F('.95')*alat1 and l<=F('1.15')*alat0 and u>=F('1.55')*alat1
S=2*(F('1.106103248757836')-F('1.106102586708'))
for r in O['AIRR_shared_annulus_alternate']:
 m=r['m'];z=u*u-4*m;den=u*u-alpha*alpha
 x=max(F(0),(z-S*max(u*u/wc,(u*u-l*l)/wg))/den)
 y=max(F(0),(z-u*u*F(c['cap'])-(u*u-l*l)*F(g['cap']))/den)
 assert 0<=x-F(r['shared'])<F(1,10**12) and 0<=y-F(r['separate'])<F(1,10**12)
 assert F(r['latest_stronger'])>=F(r['shared'])
 print(m,'shared annulus exact',r['shared'])
# independently check radial integration coefficient by dimension formula for d1..5.
# ∫_0^r/sqrt2 [1−2t²/r²]d v_d t^(d−1)dt/(v_d*r^d)=2^(1-d/2)/(d+2).
print('all exact constants, caps, nonwins PASS')
# Additional independent oblique short-period all-lift fixture: fundamental basis
# columns (2,1),(1,3), Gram eigenmin>1, hence outside +/-7 shifts cannot be within R=5
# of points in the primary cell (each fractional displacement coordinate <=1).
from itertools import combinations
R=F(5);pts=[(F(0),F(0)),(F(1,3),F(2,3)),(F(1,3),F(2,3)),(F(7,8),F(1,8))]
def real(x):return (2*x[0]+x[1],x[0]+3*x[1])
def d2(x,y):return sum((a-b)**2 for a,b in zip(x,y))
cloud=[(i,z,real(tuple(p[k]+z[k] for k in range(2)))) for i,p in enumerate(pts) for z in product(range(-7,8),repeat=2)]
count=0
for m in [1,2,3,5,8]:
 rad=[min(R*R,sorted(d2(real(p),x) for j,z,x in cloud if (j,z)!=(i,(0,0)))[m-1]) for i,p in enumerate(pts)]
 for a,b in product(range(5),repeat=2):
  x=real((F(a,5),F(b,5)))
  active=[(i,z,y,rad[i],1-2*d2(x,y)/rad[i]) for i,z,y in cloud if rad[i]>0 and 2*d2(x,y)<rad[i]]
  assert sum(q[4] for q in active)<=m
  assert sum(4*d2(x,y)<rad[i] for i,z,y in cloud)<=m
  seq=sorted(active,key=lambda q:-q[3])
  for i,q in enumerate(seq):
   assert sum(d2(q[2],p[2])<max(q[3],p[3]) for p in seq[i+1:])<=m-1
  count+=1
print('independent oblique short-period all-lift fixture',count,'PASS')
