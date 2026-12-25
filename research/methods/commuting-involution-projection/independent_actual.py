"""Alternate literal integer projection and overlap planner, without helper import."""
from itertools import combinations,product
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import prod
import json
from pathlib import Path
D=json.load(open('fixtures.json'))
# True immutable graph bytes, not a fresh graph assumption.
g=Path('../qmbl_pyrochlore_even_frozen/graphS321.json').read_bytes()
assert g.decode()==D['pyro_graph']['text']
from hashlib import sha256
assert sha256(g).hexdigest()=='708688ea411cf3599c215d02ea60bdc85e359a2f3b6b53c429eb46d79362e3b2'
G=json.loads(g);links=[tuple(sorted(z[:2]))for z in G['links']]
rev=[tuple(sorted((23-i,23-j)))for i,j in links]
C=Counter(links);R=Counter(rev)
assert (sum(C.values()),sum((C-R).values()),sum((R-C).values()))==(68,40,40)
assert sum(0 in z for z in links)==2 and sum(23 in z for z in links)==4
# Graph resource planner independently derive cut product and exact contraction product dimension.
def planner(order):
 n=9;dims=[32,40,40,40,40,40,40,32]
 E=[(i,i+1,dims[i])for i in range(8)]+[(order[i],order[i+1],dims[i])for i in range(8)]
 def size(X):return prod(d for u,v,d in E if (u in X)!=(v in X))
 @lru_cache(None)
 def opt(X):
  a=set(X)
  if len(a)==1:return size(a),0
  h=min(a);rest=sorted(a-{h});p=c=None
  for k in range(len(rest)):
   for z in combinations(rest,k):
    A=set(z)|{h};B=a-A
    sa,ca=opt(frozenset(A));sb,cb=opt(frozenset(B))
    shared=prod(d for u,v,d in E if (u in A and v in B) or (v in A and u in B))
    P=max(sa,sb,size(a));Q=ca+cb+size(a)*shared
    p=P if p is None else min(p,P);c=Q if c is None else min(c,Q)
  return p,c
 return opt(frozenset(range(n)))
raw=Path('../qmbl_shastry_even_frozen/selected_integer.json').read_bytes()
assert sha256(raw).hexdigest()=='dcab064a2de69fb9aea4d455de71e77c10f0a6ebb02270daec9e06b949e7b110'
state=json.loads(raw);assert [t['shape'][2] for t in state['tensors']]==[32,40,40,40,40,40,40,32,1]
coords=list(product(range(3),repeat=2));assert list(map(tuple,state['coords']))==coords;i={a:k for k,a in enumerate(coords)}
assert planner([i[2-y,x]for x,y in coords])==(2621440000,10915676211200)
assert planner(list(reversed(range(9))))==(2560000,16077824)
print('actual pyrochlore reverse and independent C4/reversal planner PASS')
# Both prior energy overlaps: exact materialization via algebraic signs, independent helper.
j={k:json.loads(v['text']) for k,v in D.items() if k!='pyro_reversal_nonwin'}
for prefix,R,RF,scale in [('sh',('norm_rot','H_rot'),('norm_rotflip','H_rotflip'),2880),('cb',('norm_R','H_R'),('norm_RF','H_RF'),240)]:
 a,b=j[prefix+'_old'],j[prefix+'_new']
 N=int(a['norm_self'])+int(a['norm_cross']);H=int(a['H_self'])+int(a['H_cross'])
 r=int(b[R[0]])+int(b[RF[0]]);s=int(b[R[1]])+int(b[RF[1]])
 baseline=F(H,N*scale);plus=F(H+s,(N+r)*scale);minus=F(H-s,(N-r)*scale)
 Dcov=N*s-H*r;prob=F(N-r,2*N);c=F(Dcov,N*N*scale)
 assert Dcov<0 and 0<prob<1 and plus<baseline<minus
 assert plus-baseline==c/(1+F(r,N)) and minus-baseline==-c/(1-F(r,N))
 assert (1-prob)*plus+prob*minus==baseline
 print(prefix,'exact energies',float(baseline),float(plus),float(minus),'cov',float(c),'odd weight',float(prob))
# Actual spin-H8 = 8 Hphysical from geometry all unordered pairs periodic minimal steps.
coords=[(i%4,i//4)for i in range(16)]
def dist(a,b):return min((a-b)%4,(b-a)%4)
edges=[(a,b,2 if dx+dy==1 else 1) for a,b in combinations(range(16),2) for dx,dy in [(dist(coords[a][0],coords[b][0]),dist(coords[a][1],coords[b][1]))] if (dx+dy==1 or dx==dy==1)]
assert Counter(w for a,b,w in edges)=={2:32,1:32}
# Gather with swap −I across each weighted bond, not direct spin flip scattering.
def H8(v):
 out=defaultdict(int)
 for s,c in v.items():
  out[s]-=sum(w for a,b,w in edges)*c
  for a,b,w in edges:
   t=s
   if ((s>>a)&1)!=((s>>b)&1):t=s^(1<<a)^(1<<b)
   out[t]+=2*w*c
 return {s:c for s,c in out.items()if c}
p=[[y+4*x for x,y in coords],[(-x)%4+4*((-y)%4)for x,y in coords]]
for a in p:
 assert all(a[a[i]]==i for i in range(16))
 assert Counter((min(a[i],a[j]),max(a[i],a[j]),w)for i,j,w in edges)==Counter(edges)
assert all(p[0][p[1][i]]==p[1][p[0][i]]for i in range(16))
def trans(s,p):return sum(1<<p[i]for i in range(16)if s>>i&1)
def proj(v,p,c):
 out=defaultdict(int,v)
 for s,z in v.items():out[trans(s,p)]+=c*z
 return {s:z for s,z in out.items()if z}
# Dimer singlet product independent enumerate 256 choices.
v={sum(1<<(2*i+a)for i,a in enumerate(bits)):(-1)**sum(bits)for bits in product(range(2),repeat=8)}
dot=lambda v,w:sum(z*w.get(s,0)for s,z in v.items())
expected=[['-3/8','-63/152','-3/8','-7/20','-7/20'],['-3189/7840','-71061/157840','-16089/39248','-883/2356','-883/2356'],['-3451083/8015672','-40765809/85781200','-325531/747056','-3608403/9184064','-3608403/9184064'],['-7584389781/16910128928','-47356853169/96190869152','-3248662687/7146439520','-1864809131/4585551584','-1864809131/4585551584']]
for k in range(4):
 assert all(s.bit_count()==8 for s in v)
 Hv=H8(v);n=dot(v,v);h=dot(v,Hv);raw=[F(h,128*n)]
 nsum=hsum=0
 for m in range(4):
  z=v
  for l in range(2):z=proj(z,p[l],-1 if m>>l&1 else 1)
  assert z and all(s.bit_count()==8 for s in z)
  nn=dot(z,z);hh=dot(z,H8(z));nsum+=nn;hsum+=hh
  raw.append(F(hh,128*nn))
 assert nsum==16*n and hsum==16*h
 assert [str(x)for x in raw]==expected[k]
 print('fresh16P dose',k,'PASS',*raw)
 if k==2:assert raw[0]-raw[1]==F(3840914089881,85949245370800)
 v={s:128*v.get(s,0)-Hv.get(s,0)for s in set(v)|set(Hv)}
 v={s:x for s,x in v.items()if x}
print('independent actual all16 character trials, prior ratios and geometry PASS')
