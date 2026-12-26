from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
S=10**90
def up(x): return F(-((-x.numerator*S)//x.denominator),S)
def lo(x): return F(x.numerator*S//x.denominator,S)
def exp_pair(x):
 assert x>=0
 t=0
 while x>1:
  x/=2;t+=1
 s=sum(x**j/factorial(j) for j in range(101))
 tail=x**101/factorial(101)/(1-x/102)
 a,b=lo(s),up(s+tail)
 for i in range(t):a,b=lo(a*a),up(b*b)
 return a,b
def exp_upper(x):
 if x>=0:return exp_pair(x)[1]
 return up(1/exp_pair(-x)[0])
def atan(q,n):
 s=sum((-1)**j*q**(2*j+1)/(2*j+1)for j in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(F(1,5),40);c,d=atan(F(1,239),20);pl,ph=16*a-4*d,16*b-4*c
def root(x,n):
 s=10**20;l,h=0,s
 while F(h,s)**n<=x:h*=2
 while h-l>1:
  m=(l+h)//2
  if F(m,s)**n<=x:l=m
  else:h=m
 return F(l,s),F(h,s)
from collections import Counter
GEOMS={
 'sc': (1,lambda v:True),
 'bcc': (4,lambda v:(v[0]-v[1])%2==0 and(v[1]-v[2])%2==0),
 'fcc': (2,lambda v:sum(v)%2==0),
 'rect-3x3x2': (18,lambda v:v[0]%3==0 and v[1]%3==0 and v[2]%2==0)}
MAT={'sc':[[1,0,0],[0,1,0],[0,0,1]],'bcc':[[-1,1,1],[1,-1,1],[1,1,-1]],'fcc':[[0,1,1],[1,0,1],[1,1,0]],'rect-3x3x2':[[3,0,0],[0,3,0],[0,0,2]]}
def inverse(A):
 M=[[F(x)for x in r]+[F(i==j)for j in range(3)]for i,r in enumerate(A)];d=F(1)
 for k in range(3):
  i=next(i for i in range(k,3)if M[i][k]);M[k],M[i]=M[i],M[k];d*=(-1 if k!=i else 1)*M[k][k];p=M[k][k];M[k]=[x/p for x in M[k]]
  for i in range(3):
   if i!=k:
    p=M[i][k];M[i]=[a-p*b for a,b in zip(M[i],M[k])]
 return d,[r[3:]for r in M]
K=8
Y=[F(t)for t in ('0.1','0.2','1/3','0.5','0.75','1','1.5','2','3','4','8')]
def hist(g):
 d,ok=GEOMS[g];det,Ainv=inverse(MAT[g]);assert det==d
 H=Counter();M=[Counter()for i in range(3)];vset=set()
 for v in product(range(-K,K+1),repeat=3):
  assert ok(v)==all(sum(Ainv[i][j]*v[j]for j in range(3)).denominator==1 for i in range(3))
  if not any(v)or not ok(v):continue
  vset.add(v);q=sum(k*k for k in v);H[q]+=1
  for i,k in enumerate(v):M[i][q]+=k*k
 for v in vset:
  for j in range(3):
   assert tuple(-k if i==j else k for i,k in enumerate(v))in vset
 n0=min(H);assert sum(M[i][n0]for i in range(3))==n0*H[n0]
 return d,H,M,n0
def moment(x,K0=K):
 n=K0+1;v=up(x**(2*n+1));w=up(x**(n*n));assert v<1
 T0=up(w/(1-v));T2=up(w*(n*n/(1-v)+2*n*v/(1-v)**2+v*(1+v)/(1-v)**3))
 theta=up(1+2*sum(up(x**(j*j))for j in range(1,n))+2*T0)
 U2=up(2*sum(j*j*up(x**(j*j))for j in range(1,n))+2*T2)
 # union over omitted physical Cartesian cube, all Z^3 tail majorizes sublattice
 R=up(6*T0*theta*theta)
 Q=up(2*T2*theta*theta+4*T0*U2*theta)
 return R,Q
A=json.loads(Path('inputs.json').read_text())
assert len(A)==4 and set(x['meta']['lattice']for x in A)==set(GEOMS)
for x in A:assert x['sha']==x['live'] and x['meta']['model']=='HEG3D'and x['meta']['boundary']=='P'and x['meta']['params']['twist']=='Gamma'
rows=[];short=[]
for g in GEOMS:
 d,H,M,n0=hist(g);dl,dh=root(F(d*d),3)
 short.append(dict(shape=g,det=d,shortest_int_sq=n0,multiplicity=H[n0],coordinate_moments=[C[n0]for C in M],norm2_lo=str(F(n0,dh)),norm2_hi=str(F(n0,dl))))
 assert n0*pl*pl/dh>3 # all terms y exp(-pi²y norm²) decreasing for y>=1/3
 for y in Y:
  x=exp_upper(-pl*pl*y/dh)
  pw={q:up(x**q)for q in H};R,Q=moment(x)
  R=up(R+sum(H[q]*v for q,v in pw.items()))
  C=[up((Q+sum(m[q]*v for q,v in pw.items()))/dl)for m in M]
  Cmax=max(C)
  if R>=1:
   rows.append(dict(shape=g,y=str(y),status='denominator_nonwin',R=str(R),cap=None,flux_cap=None));continue
  p=up(2*ph*ph*y*Cmax/(1-R));f=up(2*R/(1-R*R))
  rows.append(dict(shape=g,y=str(y),status='material'if p<1 else 'nonmaterial',R=str(R),cap=str(p),flux_cap=str(f),coord_upper=list(map(str,C))))
  print(g,y,float(p),float(f),flush=True)
assert len(rows)==44
P=json.loads(Path('prior_sc_axis.json').read_text());old={F(r['y']):r for r in P['unique_y']};sc={F(r['y']):r for r in rows if r['shape']=='sc'}
comp=[]
for r in rows:
 if r['shape']=='sc' or r['cap']is None:continue
 y=F(r['y']);a=sc[y];assert a['cap']is not None
 q=dict(shape=r['shape'],y=r['y'],curvature_vs_sc_tensor=F(r['cap'])<F(a['cap']),flux_vs_sc_allvector=F(r['flux_cap'])<F(a['flux_cap']))
 if y in old and old[y]['cap']is not None:q['curvature_vs_prior_sc_axis']=F(r['cap'])<F(old[y]['cap'])
 comp.append(q)
print('matched shape comparisons',len(comp),'tensor',sum(r['curvature_vs_sc_tensor']for r in comp),'flux',sum(r['flux_vs_sc_allvector']for r in comp),'prior axis',sum(r.get('curvature_vs_prior_sc_axis',False)for r in comp),flush=True)
# Independent primal Gaussian at zero residue: reciprocal Cartesian integer lattices.
# Conditional second moment equals direct positive ratio, no Poisson series.
direct=[]
for g in GEOMS:
 d=GEOMS[g][0];dl,dh=root(F(d*d),3)
 denom={'sc':1,'bcc':4,'fcc':4,'rect-3x3x2':36}[g]
 al,ah=dl/denom,dh/denom
 ok={'sc':lambda p:True,'bcc':GEOMS['fcc'][1],'fcc':GEOMS['bcc'][1],
     'rect-3x3x2':lambda p:p[0]%2==0 and p[1]%2==0 and p[2]%3==0}[g]
 HH=Counter();MM=[Counter()for i in range(3)]
 for p in product(range(-16,17),repeat=3):
  if not ok(p):continue
  q=sum(x*x for x in p);HH[q]+=1
  for i in range(3):MM[i][q]+=p[i]*p[i]
 for y in map(F,('0.5','1','2')):
  xl=lo(1/exp_pair(ah/y)[1]);xh=exp_upper(-al/y)
  LP=[F(1)];HP=[F(1)]
  for q in range(max(HH)):LP.append(lo(LP[-1]*xl));HP.append(up(HP[-1]*xh))
  T,U=moment(xh,16)
  zl=sum(HH[q]*LP[q]for q in HH);zh=up(T+sum(HH[q]*HP[q]for q in HH))
  cap=F(next(r['cap']for r in rows if r['shape']==g and F(r['y'])==y));iv=[]
  for m in MM:
   l=lo(1-2*ah/y*(U+sum(m[q]*HP[q]for q in HH))/zl)
   h=up(1-2*al/y*sum(m[q]*LP[q]for q in HH)/zh)
   assert -cap<=l<=h<=cap
   iv.append([str(l),str(h)])
  direct.append(dict(shape=g,y=str(y),bounds=iv))
  print('independent primal zero residue',g,y,'PASS',flush=True)
assert len(direct)==12
out=dict(shortest=short,rows=rows,comparisons=comp,primal_controls=direct)
if Path('rows.json').exists():assert out==json.loads(Path('rows.json').read_text())
print('all44 shape/temperature rows, material',sum(r['status']=='material'for r in rows),'denom fail',sum(r['status']=='denominator_nonwin'for r in rows),flush=True)
print('ROWS='+json.dumps(out,separators=(',',':')))
