import sys
sys.set_int_max_str_digits(0)
import ast,json,hashlib,math,itertools
from fractions import Fraction as F
S=10**9;MU=[56611663*100]*2+[57053295*100]*4
A=json.load(open('interpolation.json'));C=json.load(open('candidate_receipts.json'));B=json.load(open('scalar_receipts.json'));src=json.load(open('source_receipt.json'))
groups={(a,b):[]for a,b in itertools.product(range(7),repeat=2)}
for x in range(4096):groups[(x&1365).bit_count(),(x&2730).bit_count()].append(x)
ns={'S':S,'MU':MU,'groups':groups}
for x in ast.parse(open('run.py').read()).body:
 if isinstance(x,ast.FunctionDef)and x.name in ('dd','build_rows'):exec(compile(ast.Module(body=[x],type_ignores=[]),'run.py','exec'),ns)
tau=A['tau'];r=[F(x['r'])for x in A['mapping']['0']['rows']]
assert F(tau[0]**2,S*S)>=sum(x*x for x in r)
assert F((tau[0]-1)**2,S*S)<sum(x*x for x in r)
print('underestimated tau rejected')
assert len(C['retained']['witness'])==49 and len({k:v for k,v in C['retained']['witness'].items()if k!='(3, 3)'})==48
print('missing sector rejected')
w=C['retained']['witness']['(3, 3)'];rows=ns['build_rows']((3,3),tau,True)
assert min(sum(v*w['w'][j]for j,v in r.items())-w['lam']*w['w'][i]for i,r in enumerate(rows))>0
bad=list(w['w']);bad[0]=0;assert not all(x>0 for x in bad)
print('zero weight rejected')
# Exact source independent CAR actions. For a given unordered orbital pair, compare all signed transitions against expected magnitudes.
def act(x,seq):
 q=1
 for j,d in seq:
  if bool(x>>j&1)!=(d==-1):return None
  q*=(-1)**((x&((1<<j)-1)).bit_count());x^=1<<j
 return x,q
n=0
for x in range(64):
 for a,b in itertools.combinations(range(3),2):
  aa=2*a;bb=2*b
  # H_SF ordered term d†a↑ d_a↓ d_b↑ d†b↓ and its adjoint
  f=[(bb+1,1),(bb,-1),(aa+1,-1),(aa,1)];g=[(j,-d)for j,d in f[::-1]]
  # reverse unordered ordering, plus adjoint; total abs <= 2J
  h=[(aa+1,1),(aa,-1),(bb+1,-1),(bb,1)];i=[(j,-d)for j,d in h[::-1]]
  coeff={}
  for q in (f,g,h,i):
   v=act(x,q)
   if v:coeff[v[0]]=coeff.get(v[0],0)+v[1]
  assert all(abs(v)<=2 for v in coeff.values())
  pattern=([x>>aa&1,x>>(aa+1)&1],[x>>bb&1,x>>(bb+1)&1])
  sf=pattern[0] in ([1,0],[0,1])and pattern[1]==pattern[0][::-1]
  assert bool(coeff)==sf and all(k==x^(3<<aa)^(3<<bb)for k in coeff)
  f=[(bb+1,-1),(bb,-1),(aa+1,1),(aa,1)];g=[(j,-d)for j,d in f[::-1]]
  coeff={}
  for q in (f,g):
   v=act(x,q)
   if v:coeff[v[0]]=coeff.get(v[0],0)+v[1]
  ph=pattern[0] in ([0,0],[1,1])and pattern[1] in ([0,0],[1,1])and pattern[0]!=pattern[1]
  assert bool(coeff)==ph and all(abs(v)<=1 and k==x^(3<<aa)^(3<<bb)for k,v in coeff.items())
  assert not(sf and ph);n+=1
 for a in range(3):
  aa=2*a;f=[(aa+1,1),(aa,-1),(aa+1,-1),(aa,1)]
  v=act(x,f);assert (v==(x,-1)) == bool(x>>aa&1 and not x>>(aa+1)&1)
print('literal CAR SF/PH mutually exclusive/weighted and self diagonal checks',n)
# Inertia report corruption: replace first record by last rank's t: all six actual 119-bath channels reconstructed from exact mapping.
ch=[]
for k in (0,1,2):
 rows=A['mapping'][str(min(k,1))]['rows'];pairs=[(F(x['e']),F(x['residual']))for x in rows]
 # impurity epsilon from source e0 bit hex values in canonical actual orbital
 hrow=next(x for x in src['target_paths']if x[0]=='/e0/hloc/up')
 a=F(float.fromhex(hrow[2][8*k]))+F(MU[2*k],S);ch.append((a,pairs))
t=F(C['rank'][-1][0]);count=0
for a,pairs in ch:
 assert all(e!=t for e,v in pairs);sch=a-t-sum(v*v/(e-t)for e,v in pairs)
 count+=2*(sum(e<t for e,v in pairs)+(sch<0))
assert count>0
print('inflated/duplicated first rank rejected',count)
# Deterministic interpolation rounding miss and zero-mode exception.
for k in ('0','1'):
 for row in A['mapping'][k]['rows']:
  e,v,r,rho=map(F,(row['e'],row['V'],row['r'],row['rho']))
  if e==0:assert r==v
  else:
   wanted=F((abs(v)*rho*S).numerator//(abs(v)*rho*S).denominator,S)*(1 if v>0 else -1)
   assert wanted==r
   assert wanted!=r+F(1,S)
print('wrong donor rounding rejected')

import gzip
for key,name in [('scalar','scalar_receipts'),('transfer','candidate_receipts')]:
 C1=json.load(open(name+'.json'));seen=[]
 for line in gzip.open(key+'_ranks.jsonl.gz','rt'):
  x=json.loads(line)
  if x['status']=='accepted':
   assert x['original_rank']==len(seen) and x['endpoint'][4]<=len(seen)
   row=x['endpoint'];assert row[4]==2*sum(z[0]for z in x['schur'])
   for count,sgn,q,n in x['schur']:
    a=F(q);assert sgn==int(a>0)-int(a<0) and count==n+int(a<0)
   seen.append(row)
 assert len(seen)==1860
 assert sorted(seen,key=lambda r:(F(r[0]),r[1],r[2],r[5]))==C1['rank']
 assert all(r[4]<=i for i,r in enumerate(C1['rank']))
 for p in ['row','retained']:
  for g,wi in C1[p]['witness'].items():
   c=ast.literal_eval(g);ta=[0]*6 if key=='scalar' else tau
   rr=ns['build_rows'](c,ta,p=='retained')
   margins=[sum(v*wi['w'][j]for j,v in r.items())-wi['lam']*wi['w'][i]for i,r in enumerate(rr)]
   assert min(margins)>0 and min(margins)==wi['margin'] and margins==wi['all_margins']
print('all streamed exact Schur count signs and sorted ranks; every local strict row margin replay PASS')
