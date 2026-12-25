from itertools import product,combinations
from collections import Counter
R=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)];C=[(0,0),(1,1),(2,-1)];P=sorted((x+i,y+j,s)for x,y,s in R for i,j in C);assert len(P)==18
coords=[(0,0),(3,0),(0,3),(3,3)]
T={ (x+a,y+b,s):(k,i) for k,(a,b)in enumerate(coords)for i,(x,y,s)in enumerate(P)};assert len(T)==72
# exact physical distance on honeycomb, direct candidate local graph
def d(a,b):
 x,y,s=a;u,v,t=b;dx=3*(u-x)+t-s;dy=3*(v-y)+t-s
 return dx*dx+dy*dy+dx*dy
expected={tuple(sorted((T[a],T[b]))):d(a,b)for a,b in combinations(T,2)if d(a,b)in(3,9)}
count=Counter(expected.values());print('tile internal',count)
assert sum(count.values())==254
for X,Y in[(12,12),(18,12),(24,24)]:
 E=Counter()
 for x,y in product(range(X),range(Y)):
  # A connects B (0,0),(-1,0),(0,-1). Same sublattice +x,+y,diagonal x−y.
  for dx,dy in[(0,0),(-1,0),(0,-1)]:
   e=tuple(sorted(((x,y,0),((x+dx)%X,(y+dy)%Y,1))));E[e,3]+=1
  for s in(0,1):
   for dx,dy in[(1,0),(0,1),(1,-1)]:
    e=tuple(sorted(((x,y,s),((x+dx)%X,(y+dy)%Y,s))));E[e,9]+=1
 assert set(E.values())=={1}and len(E)==9*X*Y
 maps={}
 for a,b in product(range(0,X,6),range(0,Y,6)):
  tile={}
  for(x,y,s),k in T.items():
   q=((x+a)%X,(y+b)%Y,s);assert q not in maps;maps[q]=(a,b,k);tile[q]=k
  loc={tuple(sorted((tile[u],tile[v]))):d for (u,v),d in E if u in tile and v in tile}
  assert loc==expected
 assert len(maps)==2*X*Y
 print('PASS exact independent torus tile identities',X,Y)

# Enumerate every connected induced three-site graph on finite periodic honeycomb; all bounded local geometries then covered.
X=Y=12;adj=defaultdict(dict) if False else {}
for x,y,s in product(range(X),range(Y),range(2)):adj[x,y,s]={}
for x,y in product(range(X),range(Y)):
 for dx,dy in[(0,0),(-1,0),(0,-1)]:
  a=(x,y,0);b=((x+dx)%X,(y+dy)%Y,1);adj[a][b]=adj[b][a]=3
 for s in(0,1):
  for dx,dy in[(1,0),(0,1),(1,-1)]:
   a=(x,y,s);b=((x+dx)%X,(y+dy)%Y,s);adj[a][b]=adj[b][a]=9
patterns=set()
for v,N in adj.items():
 for a,b in combinations(N,2):patterns.add(tuple(sorted([N[a],N[b],adj[a].get(b,0)])))
assert patterns=={(3,3,9),(0,3,9),(9,9,9),(0,9,9)}
print('PASS exact all connected trimer types',sorted(patterns))
from fractions import Fraction as F
for j,u,l in [(F(1,4),F(-426719952,10**9),F(-45598185,10**8)),(F(3,10),F(-416295983,10**9),F(-4523,10**4))]:
 floor=F(-3,8);gap=floor-u;print('3-producible',j,'floor',floor,'gap',gap,'outside weight',gap/(floor-l))

# Complete-square identity B_NNN=A_NN^2−3I exact on compatible torus.
for v,N in adj.items():
 paths=Counter(w for u,d in N.items()if d==3 for w,d2 in adj[u].items()if d2==3)
 assert paths==Counter({v:3,**{w:1 for w,d in N.items()if d==9}})
print('PASS all two-step nearest walk coefficients')
