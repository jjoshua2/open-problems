"""Actual QMBL t-J source geometries, exact NN and weighted absolute-hop edge census."""
from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
import math,re
QH=10;QS=20
def graph(d):
 name=d['instance_id'].split('/')[1];N=d['n_sites'];B=d['boundary'];p=d['params'];assert d['model']=='tJ' and p['t']==1 and p['nn_term'] is True and set(p).issubset({'t','J','N_up','N_dn','nn_term','t2','t3'})
 if name.startswith('honeycomb-flake24'):
  assert N==24 and B=='O' and 'seven hexagons' in d['cluster']
  v=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
  centers=[(0,0)]+[(v[i][0]+v[(i+1)%6][0],v[i][1]+v[(i+1)%6][1])for i in range(6)]
  S=set();E=set();hexes=[]
  for a,b in centers:
   P=[(x+a,y+b)for x,y in v];S.update(P);hexes.append(P)
   E.update(tuple(sorted((P[i],P[(i+1)%6])))for i in range(6))
  X=sorted(S);ix={x:i for i,x in enumerate(X)}
  nn={tuple(sorted((ix[a],ix[b])))for a,b in E}
  assert len(X)==24 and len(nn)==30 and sorted(Counter(x for x,y in S).values())==[2,2,3,3,3,3,4,4]
  assert [Counter(x for x,y in S)[i]for i in sorted(set(x for x,y in S))]==[2,3,3,4,4,3,3,2]
  assert Counter(Counter(i for e in nn for i in e).values())=={2:12,3:12}
  # Independent geometric distance rule (three transformed hex edge directions).
  allowed={(2,0),(-2,0),(1,1),(-1,-1),(1,-1),(-1,1)}
  assert nn=={(i,j)for i,j in combinations(range(N),2)if (X[j][0]-X[i][0],X[j][1]-X[i][1])in allowed}
  return N,nn,{e:QH for e in nn},None,[tuple(ix[x]for x in H)for H in hexes],dict(kind='honeycomb',sites=X,nn=len(nn))
 if name.startswith('square_')and N in(18,26,32):
  a,b={18:(3,3),26:(5,1),32:(4,4)}[N];assert B=='P' and a*a+b*b==N
  key=lambda x,y:((a*x+b*y)%N,(-b*x+a*y)%N)
  reps={key(x,y):(x,y)for x,y in product(range(N),repeat=2)}
  assert len(reps)==N and key(a,b)==key(-b,a)==key(0,0)
  X=list(sorted(reps));ix={x:i for i,x in enumerate(X)}
  pos=[reps[x]for x in X]
  def lookup(x,y):return ix[key(x,y)]
  anchors=pos
  geo=dict(kind='tilted',a=a,b=b)
 else:
  if name.startswith(('ladder','rectangular')):L,M=map(int,re.search(r'(\d+)x(\d+)',name).groups())
  else:L=M=math.isqrt(N)
  assert L*M==N
  # ladders: legs along long y axis only. PO cylinder: first (6) axis periodic.
  px=B in('P','PO')and not name.startswith('ladder')
  py=B in('P','A')
  if B=='PO':assert 'periodic along the 6-site direction' in d['cluster'] and L==6;py=False
  if B=='A':assert name.startswith('ladder-3x6')and 'antiperiodic along the legs' in d['cluster']
  X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)};pos=X
  def lookup(x,y):
   if px:x%=L
   if py:y%=M
   return ix.get((x,y))
  anchors=list(product(range(L)if px else range(-2,L),range(M)if py else range(-2,M)))
  geo=dict(kind='rect',L=L,M=M,px=px,py=py,boundary=B)
 def shell(offsets):
  C=Counter()
  for x,y in pos:
   i=lookup(x,y);assert i is not None
   for dx,dy in offsets:
    j=lookup(x+dx,y+dy)
    if j is None:continue
    assert i!=j;C[tuple(sorted((i,j)))]+=1
  assert all(v==1 for v in C.values()),(name,C)
  return set(C)
 nn=shell([(1,0),(0,1)])
 if geo['kind']=='tilted':assert len(nn)==2*N
 else:
  expected=(L*M if px else (L-1)*M)+(L*M if py else L*(M-1));assert len(nn)==expected
 hop={e:QH for e in nn}
 for tag,offsets in [('t2',[(1,1),(1,-1)]),('t3',[(2,0),(0,2)])]:
  if tag in p:
   E=shell(offsets);assert len(E)==2*N and not set(hop)&E
   w=abs(F(p[tag]))*QH;assert w.denominator==1 and w>0
   hop.update((e,int(w))for e in E)
 P=[]
 for x,y in anchors:
  S=tuple(lookup(x+a,y+b)for a,b in product(range(3),repeat=2))
  V=[r for r in S if r is not None]
  if not V:continue
  assert len(V)==len(set(V));P.append(S)
 cov=Counter();spin=Counter();site=Counter()
 for S in P:
  site.update(s for s in S if s is not None)
  for i,j in combinations(range(9),2):
   a,b=divmod(i,3);c,e=divmod(j,3)
   if abs(a-c)+abs(b-e)==1 and S[i]is not None and S[j]is not None:
    k=tuple(sorted((S[i],S[j])));cov[k]+=1;spin[k]+=54 if 4 in(i,j)else 3
 assert site==Counter({i:9 for i in range(N)})and cov==Counter({e:6 for e in nn})and spin==Counter({e:6*QS for e in nn})
 geo.update(nn=len(nn),weighted_hop=len(hop),patches=len(P))
 return N,nn,hop,P,None,geo
