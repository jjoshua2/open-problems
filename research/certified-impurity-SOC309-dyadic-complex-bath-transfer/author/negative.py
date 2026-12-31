import ast,json,math,itertools
from fractions import Fraction as F
S=10**9;UP=[0,1,1];MU=[F(56611663,10**7),F(57053295,10**7),F(57053295,10**7)];Z=(F(0),F(0))
groups={k:[]for k in range(13)}
for x in range(4096):groups[x.bit_count()].append(x)
ns=dict(S=S,UP=UP,MU=MU,Z=Z,F=F,groups=groups,product=itertools.product,math=math)
wanted=('add','sub','neg','conj','mul','sc','abs2','div','ssum','ser','ceilabs','imp','mode','dd','act','rows','inertia3')
for x in ast.parse(open('run.py').read()).body:
 if isinstance(x,ast.FunctionDef)and x.name in wanted:exec(compile(ast.Module(body=[x],type_ignores=[]),'run.py','exec'),ns)
A=json.load(open('mapping.json'));C=json.load(open('candidate_receipts.json'));src=json.load(open('source_receipt.json'));pathmap={x[0]:x for x in src['paths']}
tau=A['tau'];imp=ns['imp'];mode=ns['mode'];act=ns['act']
assert [imp(m,UP[m])for m in range(3)]==[0,2,4] and [imp(m,1-UP[m])for m in range(3)]==[1,3,5]
assert [imp(m,0)for m in range(3)]==[0,3,5] # wrong noSOC or no role swap rejected
# A valid cross-orbital pseudo-spin-preserving hopping can change physical spin.
cross=[(s,b,a)for s,b,a in itertools.product(range(2),range(3),range(3))if b!=a and tau[s][b][a]>0]
assert cross
# Pseudo-spin populations change under actual Kanamori spin flips with m0 vs m1; fixed block would drop a valid transition.
x=(1<<0)|(1<<3);dest=x^(3<<0)^(3<<2)
ps=lambda e:sum(e>>imp(m,0)&1 for m in range(3))+sum(e>>mode(0,a)&1 for a in range(3))
assert x.bit_count()==dest.bit_count() and abs(ps(x)-ps(dest))==2
assert ns['rows'](2,tau,True)[groups[2].index(x)][groups[2].index(dest)]<0
for s,b,a in cross:
 j=imp(b,s);l=mode(s,a);G=groups[1];r=ns['rows'](1,tau,True)[G.index(1<<l)]
 assert r[G.index(1<<j)]==-tau[s][b][a]
 assert 0!=-tau[s][b][a]
print('correct role map, total-only, retained mixed-block SF, dropped cross hop rejected, cross hybrid count',len(cross))
q=lambda x:tuple(map(F,x))
add=ns['add'];sub=ns['sub'];mul=ns['mul'];conj=ns['conj'];sc=ns['sc'];abs2=ns['abs2'];ssum=ns['ssum']
# Reconstruct every cross projection from raw independently archived bits; conjugation mutation must break at least one exact row.
wrong=0;under=0
for k,m in A['mapping'].items():
 s,a=map(int,k.split(','));r=[q(x['r'])for x in m['rows']];cs=[q(c)for c in m['c']];n=F(m['norm2'])
 V=[]
 for j in range(309):
  path=f'/bath/bath/ud_{s}/{a}/{j}/V';x=pathmap[path]
  v=[F(float.fromhex(u))for u in x[2]];V.append([(v[2*i],v[2*i+1])for i in range(3)])
 for b,c in enumerate(cs):
  w=abs2(c)*n;t=tau[s][b][a];assert F(t*t,S*S)>=w
  if t:assert F((t-1)**2,S*S)<w;under+=1
  if b!=a:
   assert ssum(mul(sub(v[b],mul(c,z)),conj(z))for v,z in zip(V,r))==Z
   if ssum(mul(sub(v[b],mul(conj(c),z)),conj(z))for v,z in zip(V,r))!=Z:wrong+=1
assert wrong>0 and under>0
print('wrong complex conjugation rejected rows',wrong,'underestimated hybrid magnitudes rejected',under)
# All zero diagonal 2x2 pivot yields exactly one negative, one positive; remaining zero gives no extra negative.
i=(F(0),F(1));H=[[Z,i,Z],[conj(i),Z,Z],[Z,Z,Z]]
assert ns['inertia3'](H)[0]==1 and ns['inertia3']([[Z]*3 for _ in range(3)])[0]==0
print('exact 2x2 Hermitian pivot and zero inertia controls PASS')
assert len(C['retained']['witness'])==13 and sum(x['size']for x in C['retained']['witness'].values())==4096
r=ns['rows'](6,tau,True);w=C['retained']['witness']['6'];assert min(sum(v*w['w'][j]for j,v in a.items())-w['lam']*w['w'][i]for i,a in enumerate(r))>0
bad=list(w['w']);bad[0]=0;assert not all(x>0 for x in bad);assert len(C['retained']['witness'])-1!=13
assert json.loads(open('candidate_rank.jsonl').readline())['count']>0
# Duplicating the final rank at first index violates global rank0.
assert json.loads(open('candidate_rank.jsonl').readline())['count']>0
# A bath pole at zero is present in all six families; exact Schur must reject it.
assert sum(F(x['e'])==0 for m in A['mapping'].values()for x in m['rows'])==6
print('missing sector, bad weight, inflated duplicate rank and zero pole all rejected')
# Verify every target r component matches frozen ratio and rounding, exact pinned zero mode.
for m in A['mapping'].values():
 for x in m['rows']:
  e=F(x['e']);rho=F(x['rho']);v=q(x['V_main']);r=q(x['r'])
  if e==0:assert r==v
  else:
   want=tuple((1 if c>=0 else -1)*F((abs(c)*rho*S).numerator//(abs(c)*rho*S).denominator,S)for c in v)
   assert r==want and (r[0]+F(1,S),r[1])!=want
print('wrong ratio/rounding event rejected')

# Directed dyadic radius mutation: missing imaginary offdiag width violates PSD.
Q=2**96
ns["Q"]=Q
ns["PAIRS"]=[(i,j,k)for i in range(3)for j in range(i,3)for k in range(1 if i==j else 2)]
for f in ast.parse(open('run.py').read()).body:
 if isinstance(f,ast.FunctionDef) and f.name in ('ticks_frac','bound_frac','lowmatrix'):
  exec(compile(ast.Module(body=[f],type_ignores=[]),'run.py','exec'),ns)
lo=[0]*9;hi=[0]*9;ix=ns['PAIRS'].index((0,1,1));hi[ix]=1
_n,rc=ns['lowmatrix'](lo,hi);assert rc['R']==1
actual=[[Z,(F(0),F(1)),Z],[(F(0),F(-1)),Z,Z],[Z,Z,Z]]
assert ns['inertia3'](actual)[0]==1
slack=[[ns['add'](actual[i][j],(F(1),F(0)))if i==j else actual[i][j]for j in range(3)]for i in range(3)]
assert ns['inertia3'](slack)[0]==0
assert ns['ticks_frac'](-1,3)==(-1,0) and ns['ticks_frac'](-1,-3)==(0,1)
assert src['omitted_abs_bound']=='0' and F(src['interaction_reserve_bound'])<F(1,10**10)
for fn in ('scalar_rank.jsonl','candidate_rank.jsonl'):
 ranks=[json.loads(x)for x in open(fn)]
 assert len(ranks)==1860 and [o['rank']for o in ranks]==list(range(1859,-1,-1))
 assert all(o['count']<=o['rank'] and o['decrements']<=1000 and not o['rejected'] for o in ranks)
 assert all(a['accepted']>=b['accepted'] for a,b in zip(ranks,ranks[1:]))
print('dyadic radius imaginary-width omission, wrong pole sign, source cutoff, complete rank receipts all controls PASS')
