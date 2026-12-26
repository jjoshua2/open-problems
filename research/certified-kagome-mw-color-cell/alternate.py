from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter,defaultdict
from itertools import product,combinations,permutations
import json
from pathlib import Path
A=json.loads(Path('rows.json').read_text());cold=Path('cold.log').read_text().splitlines()[-1];assert cold.startswith('ROWS ')and json.loads(cold[5:])==A
def atan(x,n):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
al,ah=atan(F(1,2),70);bl,bh=atan(F(1,3),50);pl,pu=4*(al+bl),4*(ah+bh)
def ceil(x,n):return F(-((-x.numerator*n)//x.denominator),n)
def one_minus_cos(j,D):
 k=min(j%D,(-j)%D)
 if k==0:return F(0)
 if 2*k==D:return F(2)
 t=2*pu*k/D;assert t<pl
 return ceil(sum((-1)**(n+1)*t**(2*n)/factorial(2*n)for n in range(1,12)),10**18)
def prep(L):
 D=3*L;S=list(product(range(L),range(L),range(3)));N=len(S);delta=((0,0),(1,0),(0,1))
 # Build by sharing either honeycomb endpoint, not by translated edge template
 inc=defaultdict(list)
 for x,y,c in S:
  a,b=delta[c];inc[(0,x,y)].append((x,y,c));inc[(1,(x+a)%L,(y+b)%L)].append((x,y,c))
 E={tuple(sorted(pair))for k,v in inc.items()for pair in combinations(v,2)};assert len(E)==2*N and all(len(v)==3 for v in inc.values())
 def phase(q,v):return (3*(q[0]*v[0]+q[1]*v[1])+L*q[2]*v[2])%D
 maps=[]
 for p in permutations(range(3)):
  A0,A1=delta[p[0]],delta[p[1]];A2=delta[p[2]]
  def g(v,p=p,A0=A0,A1=A1,A2=A2):
   x,y,c=v;return ((x*(A1[0]-A0[0])+y*(A2[0]-A0[0]))%L,(x*(A1[1]-A0[1])+y*(A2[1]-A0[1]))%L,p[c])
  maps.append(g)
 maps.append(lambda v:((-v[0]-delta[v[2]][0])%L,(-v[1]-delta[v[2]][1])%L,v[2]))
 maps_all=maps+[lambda v:((v[0]+1)%L,v[1],v[2]),lambda v:(v[0],(v[1]+1)%L,v[2])]
 for g in maps_all:assert len({g(v)for v in S})==N and {tuple(sorted((g(a),g(b))))for a,b in E}==E
 e=next(iter(E));seen={e};queue=[e]
 for a,b in queue:
  for g in maps_all:
   x=tuple(sorted((g(a),g(b))))
   if x not in seen:seen.add(x);queue.append(x)
 assert seen==E
 # Derive phase pullback by actual vertex images and marked basis generator values;
 # no assumed color translation. Check color2 explicitly; r-affine for each map, independent of color linear coefficient.
 def pull(q,g):
  base=phase(q,g((0,0,0)))
  a,b,c=[(phase(q,g(v))-base)%D for v in [(1,0,0),(0,1,0),(0,0,1)]]
  if a%3 or b%3 or c%L:return None
  z=(a//3,b//3,c//L)
  for col in range(3):
   for r,s in [(0,0),(1,0),(0,1),(1,1)]:
    v=(r,s,col)
    if (phase(q,g(v))-base-phase(z,v))%D:return None
  return z
 moves={q:{v for g in maps if (v:=pull(q,g)) is not None}|{((-q[0])%L,(-q[1])%L,(-q[2])%3)}for q in S}
 assert sum(pull(q,maps[-1]) is not None for q in S)==9
 todo=set(S);orb=[];lookup={}
 while todo:
  q=min(todo);seen={q};queue=[q]
  for v in queue:
   for z in moves[v]:
    if z not in seen:seen.add(z);queue.append(z)
  assert seen<=todo;todo-=seen;O=frozenset(seen);orb.append(O)
  for z in O:lookup[z]=O
 K=(L//3,2*L//3);assert lookup[K+(0,)]==lookup[K+(1,)] and K+(2,) not in lookup[K+(0,)]
 # Exact dispersion from full graph edge phase-difference shape census.
 hist=Counter(((a[0]-b[0])%L,(a[1]-b[1])%L,(a[2]-b[2])%3)for a,b in E)
 T=[one_minus_cos(j,D)for j in range(D)]
 disp={q:sum(n*T[(3*(q[0]*dx+q[1]*dy)+L*q[2]*dc)%D]for (dx,dy,dc),n in hist.items())for q in S}
 assert disp[(0,0,0)]==0 and all(v>0 for k,v in disp.items()if k!=(0,0,0))
 assert all(len({disp[q]for q in O})==1 for O in orb)
 print('L',L,'literal edges',len(E),'symmetry orbits',len(orb),'swap retained chars9 only','K same orbit PASS',flush=True)
 return S,lookup,orb,disp,phase
# independent dual minimization: enumerate active set by dropping infeasible x at lambda; then dual lower directly.
def exc(y,N,T,G,r):
 assert y>0
 s=F(1,4)-r*y
 if s<0:return True
 assert s<=(N-r)*y
 factor=min(F(1),F(4,3*T),F(2,3)*F(111499,250000))
 allD=[(d*factor,n)for d,n in G.items()];active=allD
 while True:
  count=sum(n for d,n in active);A0=sum(d*n for d,n in active)
  if not active:
   assert s==0
   lam=max(y/d for d,n in allD);break
  lam=(count*y-s)/A0;assert lam>=0
  new=[(d,n)for d,n in active if lam*d<y]
  if len(new)==len(active):break
  if not new:
   assert s==0
   lam=max(y/d for d,n in allD);break
  active=new
 dual=sum(n*(2*lam*y-lam*lam*d if lam*d<y else y*y/d)for d,n in allD)-2*lam*s
 sqrt_upper=F(isqrt(y.numerator*10**48//y.denominator)+1,10**24)
 return dual>F(1,2*T)*(y/2+sqrt_upper/(2*N)+F(1,4*N*N))
nrow=material=og=sg=checked=0;uniq=set()
for L in [6,12,18,24]:
 S,lookup,orbits,disp,phase=prep(L);N=len(S)
 modes={'G0':(0,0,0),'Gcolor':(0,0,1),'K0':(L//3,2*L//3,0),'Kcolor1':(L//3,2*L//3,1),'Kcolor2':(L//3,2*L//3,2),'M0':(L//2,0,0)}
 group={}
 for name,Q in modes.items():
  dif=lambda q:((Q[0]-q[0])%L,(Q[1]-q[1])%L,(Q[2]-q[2])%3)
  direct=Counter(disp[dif(q)]for q in S if q!=Q);O=Counter()
  for B in orbits:
   if Q in B:continue
   # exact harmonic mean, slightly finer upward rounding than author
   dd=ceil(F(len(B))/sum(1/disp[dif(q)]for q in B),10**15);O[dd]+=len(B)
  r=len(lookup[Q]);assert sum(O.values())==N-r and sum(direct.values())==N-1
  group[name]=(direct,O,r)
 for row in A:
  if row['L']!=L:continue
  name=row['mode'];Q=modes[name];T=F(row['T']);D,O,r=group[name]
  assert row['orbit_size']==r
  phases=Counter(phase(Q,v)for v in S);k=len(phases);assert len(set(phases.values()))==1
  u={1:F(1,4)+F(1,2*N),2:F(1,4)+F(1,N),3:F(1,8)+F(3,4*N)}[k]
  baseline=min(u,F(3,4*r),F(3,4*N)+(1-F(1,N))*min(F(3,4),1/T));assert baseline==F(row['baseline'])
  direct,orb,sel=map(F,[row['direct'],row['orbit'],row['selected']])
  assert sel<=orb<=direct<=baseline
  if direct<baseline:assert exc(direct/3,N,T,D,1);checked+=1
  if orb<direct:assert exc(orb/3,N,T,O,r);checked+=1
  if name in ('K0','Kcolor1'):
   other=next(z for z in A if z['L']==L and z['T']==row['T'] and z['mode']==('Kcolor1' if name=='K0' else 'K0'))
   assert sel==min(orb,F(other['orbit'])) and lookup[Q]==lookup[modes[other['mode']]]
  else:assert sel==orb
  nrow+=1;material+=(baseline-sel>=F(1,1000));og+=orb<direct;sg+=sel<orb
  assert row['strict']==(baseline>sel) and row['material']==(baseline-sel>=F(1,1000))
  assert row['orbit_gain']==(orb<direct) and row['symmetry_gain']==(sel<orb)
  if baseline-sel>=F(1,1000):uniq.add((L,min(lookup[Q]),T))
 print('L',L,'all36 endpoint and baseline comparisons PASS',flush=True)
assert (nrow,material,len(uniq),og,sg)==(144,81,69,65,12)
print('all144,81 material/69 unique,65 grouping gains/12 counterpart,63 nonwins and',checked,'independent dual exclusions PASS')
