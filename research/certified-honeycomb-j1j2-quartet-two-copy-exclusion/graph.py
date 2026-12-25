from itertools import combinations,permutations,product
from collections import defaultdict
adj=defaultdict(dict)
L=12
for x,y in product(range(L),repeat=2):
 for dx,dy in[(0,0),(-1,0),(0,-1)]:
  a=(x,y,0);b=((x+dx)%L,(y+dy)%L,1);adj[a][b]=adj[b][a]=1
 for s in(0,1):
  for dx,dy in[(1,0),(0,1),(1,-1)]:
   a=(x,y,s);b=((x+dx)%L,(y+dy)%L,s);adj[a][b]=adj[b][a]=2
# translations: choose one root A or B. All connected sets grow by boundary.
sets={frozenset([(0,0,0)]),frozenset([(0,0,1)])}
for k in range(1,4):
 sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
ps=set();edges=list(combinations(range(4),2))
for S in sets:
 t=tuple(S);arr=[]
 for p in permutations(range(4)):arr.append(tuple(adj[t[p[i]]].get(t[p[j]],0)for i,j in edges))
 ps.add(min(arr))
print('connected4 sets',len(sets),'patterns',len(ps));print(sorted(ps))
