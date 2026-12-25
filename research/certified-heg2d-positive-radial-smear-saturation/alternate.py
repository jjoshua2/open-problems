"""Independent exact arithmetic and predecessor/source linkage. No imports from author verifier."""
import json,gzip,csv
from fractions import Fraction as F
from math import factorial,isqrt
from functools import cache
from itertools import product
X=json.load(gzip.open('frozen.json.gz')); P=json.load(gzip.open('predecessor.json.gz'))
src=json.load(open('source_independent.json'))
co={a[0]:F(a[1]) for a in csv.reader(open('current_comparators.csv'))}
oldco={a[0]:F(a[1]) for a in csv.reader(open('comparators.csv'))}
# Separate Machin interval, 45 and 24 terms. Strict alternating formula.
def atan(x,n):
 a=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
 b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(a,b),max(a,b)
a,b=atan(F(1,5),45);c,d=atan(F(1,239),24)
pi0,pi1=16*a-4*d,16*b-4*c
def root(q):
 D=10**35; m=isqrt(q.numerator*D*D//q.denominator)
 return F(m,D), F(m+1,D)
s20,s21=root(F(2));s30,s31=root(F(3))
R0,R1=pi0/(2*s21),pi1/(2*s20)
assert F(X['Cstar'][0])<=R0<R1<=F(X['Cstar'][1]) and 2*R1*R1<3 and pi0*pi0>3
# Exact alternative polynomial primitive in projected |Z| CDF H(r)=F(r)+r sum_{a>r} w/a.
def costH(r,w):
 assert len(r)==len(w) and all(v>=0 for v in w) and sum(w)==1 and all(a>0 for a in r)
 cum=F(0); W=sum(q/a for q,a in zip(w,r)); C=F(0); l=F(0)
 for h,q in sorted(zip(r,w)):
  C+=(1+W*W/2-cum*cum)*(h-l)-cum*W*(h*h-l*l)-W*W*(h**3-l**3)/3
  cum+=q;W-=q/h;l=h
 assert cum==1 and W==0
 return C
for q in X['discrete']:
 t=F(q['t']);r=[F(a)*t for a in q['radii']];w=list(map(F,q['weights']))
 assert R0<costH(r,w)<=F(q['cost'])
print('all five radial shell approximations exact via independent projected-CDF integration')
def defect(a,b,s):
 if s<=abs(a-b):return 1/s-1/max(a,b)
 if s>=a+b:return F(0)
 return (a+b-s)**2/(4*a*b*s)
pools={}
for q in X['pool']:
 radii=[F(a) for a,w in q['q']];w=[F(w,10**9) for a,w in q['q']]
 b=F(q['b']);C=costH(radii,w)
 D=sum(w[i]*w[j]*defect(a,d,b) for i,a in enumerate(radii) for j,d in enumerate(radii))
 assert C==F(q['cost']) and D==F(q['D'])>0 and C>=R0
 pools.setdefault(b,[]).append((C,D))
print('35 shell pool costs exact via cumulative integration; all defects exact via truncated relative-distance square')
# Alternative pointwise trig using Taylor's integral/Lagrange remainder at rational midpoint,
# both derivatives bounded by 1, not author's alternating one-sided endpoint recurrence.
@cache
def sincos_interval(lo,hi):
 m=(lo+hi)/2; dx=(hi-lo)/2; n=70
 s=sum((-1)**j*m**(2*j+1)/factorial(2*j+1) for j in range(n//2))
 c=sum((-1)**j*m**(2*j)/factorial(2*j) for j in range(n//2))
 e=m**n/factorial(n)+dx
 return (s-e,s+e),(c-e,c+e)
@cache
def opt(b,t):
 lo,hi=s20*b/t,s21*b/t
 assert hi<pi0
 (_,S),(C,_)=sincos_interval(lo,hi)
 D=(1+C-(pi1-lo)*S/2)/(2*b)
 assert D>0
 return R1*(t+1/t)/2,D
def capcheck(q,p,c):
 assert q['prior']==p['cap']; b=F(q['b']); assert b==F(p['b'])
 t=F(q['t']); assert t*100==int(t*100) and F(60,100)<=t<=2
 C,D=opt(b,t);assert 2*(C-c)/D<=F(q['opt_shape'])
 vals=[2*(C-c)/D for C,D in pools[b]]
 k=q['mixture_index'];assert vals[k]==min(vals) and vals[k]<=F(q['mixed_only'])
 assert F(q['pre_mix'])==min(F(q['prior']),F(q['opt_shape']))
 assert F(q['cap'])==min(F(q['pre_mix']),F(q['mixed_only']))
 assert F(q['close_fraction'])==min(1,F(q['cap']))
 return F(q['cap'])<F(q['prior'])
for mode in ('finite','tdl'):
 n=g=pre=mix=0
 for q,p in zip(X[mode],P[mode],strict=True):
  assert q['rs']==p['rs'] and F(q['c'])==F(p['c'])
  if mode=='finite':assert q['id']==p['id'] and q['sha']==p['sha']
  else:assert q['pol']==p['pol']
  for v,u in zip(q['caps'],p['caps'],strict=True):
   g+=capcheck(v,u,F(q['c']));n+=1;pre+=F(v['pre_mix'])<F(v['prior']);mix+=F(v['cap'])<F(v['pre_mix'])
 print(mode,n,'all endpoints independently directed, gains',g,'shape',pre,'additional pool',mix)
for v,u in zip(X['asymptotic'],P['asymptotic'],strict=True):capcheck(v,u,F('1.106102586708'))
print('asymptotic all seven exact directed; .5,1 =', [v['cap'] for v in X['asymptotic'] if F(v['b']) in (F(1,2),F(1))])
# Independently enumerate k shells with larger box and exact square/triangular Gram,
# formula at density 1/pi, kinetic lower per electron. Anchor source verified directly and current.
rows={s['id']:s for s in src};ratio=[]
for q in X['floors']:
 s=rows[q['id']]; N=s['N'];r=F(str(s['params']['rs'])); nu=s['params']['N_up'];nd=s['params']['N_dn'];tri=s['lattice']=='triangular'
 assert s['pin']==s['live']==q['sha'] and nu+nd==N and s['boundary']=='P' and s['model']=='HEG2D' and s['params']['twist']=='Gamma'
 assert q['id']==f"HEG2D/{s['lattice']}_{N}_P_{nu}_{nd}_{s['params']['rs']}"
 ks=sorted((F(4,3)*(i*i-i*j+j*j) if tri else F(i*i+j*j)) for i,j in product(range(-30,31),repeat=2))
 assert ks[max(nu,nd)-1]<31**2
 sh=sum(ks[:nu])+sum(ks[:nd]); k0=pi0*sh*(s30 if tri else 2)/(N*N)
 L=k0/r**2-R1/r; old=k0/r**2-F(8749,7875)/r
 assert F(q['L'])<=L and L-F(q['L'])<F(3,10**12)/min(1,r*r)
 assert F(q['old'])<=old and F(q['prior'])==oldco[q['id']] and co[q['id']]>=oldco[q['id']]
 assert F(q['L'])>F(q['old']) and F(q['L'])<co[q['id']] and not q['beats']
 ratio.append((F(8749,7875)-R0)/r/(co[q['id']]-F(q['old'])))
print('all 73 independent kinetic shell lower floors strict elementary gains, 0 active wins; ratio upper',float(max(ratio)))
