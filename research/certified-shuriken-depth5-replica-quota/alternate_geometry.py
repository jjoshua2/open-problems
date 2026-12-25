import json,math
from fractions import Fraction as F
from itertools import combinations,product,permutations
from collections import defaultdict,Counter
B=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
def edge(a,b,L):
 x,y,i=a;v,w,j=b
 dx=(4*(v-x)+B[j][0]-B[i][0])%(4*L);dy=(4*(w-y)+B[j][1]-B[i][1])%(4*L)
 dx=min(dx,4*L-dx);dy=min(dy,4*L-dy)
 return dx*dx+dy*dy==2 or (x,y)==(v,w)and i<4 and j<4 and (i-j)%2==1
alpha=F(-8439,20000);beta=F(382735,10**7);gamma=F(-398584,10**7)
ref=json.load(open('exact_rows.json'))
for L in [4,6,8]:
 P=list(product(range(L),range(L),range(6)));E={frozenset([a,b])for a,b in combinations(P,2)if edge(a,b,L)}
 G={p:set()for p in P}
 for a,b in E:G[a].add(b);G[b].add(a)
 T={frozenset([p,q,r])for p,v in G.items()for q,r in combinations(v,2)if r in G[q]}
 assert len(E)==2*len(P) and all(len(v)==4 for v in G.values())
 assert Counter(p for t in T for p in t)==Counter({p:2 for p in P})
 assert Counter(frozenset([a,b])for t in T for a,b in combinations(t,2))==Counter(E)
 assert sum(1 if p[2]<4 else -2 for p in P)==0
 S={frozenset([p])for p in P}
 for n in range(2,5):
  S={s|{q}for s in S for p in s for q in G[p]if q not in s}
  Q=defaultdict(set);gg={}
  # only translations: choose each cell origin in S, lex minimum.
  def canonical(s):
   return min(tuple(sorted(((p[0]-o[0])%L,(p[1]-o[1])%L,p[2])for p in s))for o in s)
  SS=set(map(canonical,S))
  for s in SS:
   M=[[int(q in G[p])for q in s]for p in s];ix={}
   for i,r in enumerate(M):ix.setdefault(sum(r),[]).append(i)
   patt=min(tuple(M[x[i]][x[j]]for i,j in combinations(range(n),2))for ps in product(*(permutations(ix[k])for k in sorted(ix)))for x in [sum(ps,())])
   q=sum(1 if p[2]<4 else -2 for p in s)
   cnt=Counter(len(set(s)&t)for t in T)
   g=cnt[1]-cnt[2];assert g==2*n-3*sum(patt)+6*cnt[3]
   if patt in gg:assert gg[patt]==g
   gg[patt]=g;Q[patt].add(q)
  for r in [z for z in ref if z['N']==n]:
   p=tuple(r['p']);assert sorted(Q[p])==r['q_values'] and gg[p]==r['g']
   assert alpha*n+beta*gg[p]+gamma*min(Q[p])==F(r['target'])
  assert set(Q)=={tuple(r['p'])for r in ref if r['N']==n}
  print('actual L',L,'n',n,'translations',len(SS),'graph',len(Q),flush=True)
 # direct actual block partition with periodic x only in L4,6, literal tile sizes.
 width={4:2,6:3,8:2}[L];wx=2*width;wrap=L in [4,6]
 tiles=[] 
 for x0 in ([0]if wrap else list(range(0,L,wx))):
  for y0 in range(0,L,2):
   q={(x,y,i)for x in range(x0,x0+wx)for y in range(y0,y0+2)for i in range(6)}
   inside={e for e in E if e<=q}
   def openedge(a,b):
    x,y,i=a;v,w,j=b
    dy=4*(w-y)+B[j][1]-B[i][1]
    dxs=[4*(v-x)+B[j][0]-B[i][0]+d for d in ([-4*L,0,4*L]if wrap else [0])]
    return any(dx*dx+dy*dy==2 for dx in dxs)or (x,y)==(v,w)and i<4 and j<4 and (i-j)%2==1
   assert inside=={frozenset([a,b])for a,b in combinations(q,2)if openedge(a,b)}
   assert len(inside)=={4:88,6:132,8:84}[L];tiles.append((q,inside))
 n=len(P);assert len(set().union(*(q for q,z in tiles)))==sum(len(q)for q,z in tiles)==n
 r=next(r for r in json.load(open('transfer_rows.json'))if r['L']==L)
 assert len(tiles)==r['blocks'] and sum(len(z)for q,z in tiles)==r['inside'] and len(E)-r['inside']==r['cross']
 path={4:'periodic2_rows.json',6:'periodic72_rows.json',8:'general2_rows.json'}[L]
 U=F(json.load(open('seamwork/'+path))['site'])
 assert U==F(r['U']) and 4*n*U==F(r['raw_total'])
 for f,key in [(alpha,'thermal_depth5'),(F(-383,1000),'depth4_sufficient'),(F(-313,750),'ring_sufficient')]:
  t=F(math.floor((f-U)*F(10,7)*10**6),10**6);assert f>U+F(7,10)*t and t==F(r[key])
 assert F(r['conditional_nonclass_weight'])==(alpha-U)/(alpha+F(2246893,5000000))
 print('PASS actual seam wrap/block and all 3 thresholds',L,flush=True)
