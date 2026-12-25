from itertools import product,combinations
from collections import Counter,defaultdict
# Diamond A/B centers in primitive integer triples. Spin edge A(x,y,z)->B(A+e_d).
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
for L in (3,4,6,8):
 t=defaultdict(set);spin=set()
 for A in product(range(L),repeat=3):
  for d,e in enumerate(D):
   B=tuple((x+y)%L for x,y in zip(A,e));u=(A,d)
   t[(0,A)].add(u);t[(1,B)].add(u);spin.add(u)
 N=len(spin);assert N==4*L**3 and len(t)==N//2 and all(len(v)==4 for v in t.values())
 bonds=Counter(frozenset(e)for tet in t.values()for e in combinations(tet,2))
 assert len(bonds)==3*N and set(bonds.values())=={1}
 triples=Counter(frozenset(e)for tet in t.values()for e in combinations(tet,3));assert len(triples)==2*N and set(triples.values())=={1}
 adj=defaultdict(list)
 for a,S in t.items():
  for u in S:adj[u].append(a)
 assert set(adj)==spin and all(len(v)==2 for v in adj.values())
 pairs={frozenset(v)for v in adj.values()};assert len(pairs)==N
 ng=defaultdict(set)
 for a,b in map(tuple,pairs):
  assert len(t[a]&t[b])==1 and a[0]!=b[0]
  assert len(t[a]|t[b])==7;ng[a].add(b);ng[b].add(a)
 assert all(len(v)==4 for v in ng.values())
 assert all(sum(a in p for p in pairs)==4 for a in ng) if L<=4 else True
 # All unordered open 3-center chains, central role distinct; no triangle assumption.
 chains=[(b,a,c)for b in ng for a,c in combinations(ng[b],2)]
 assert len(chains)==3*N
 cnt=Counter()
 for b,a,c in chains:
  assert a[0]==c[0]!=b[0] and not(t[a]&t[c]) and len(t[a]|t[b]|t[c])==10
  cnt[b,'central']+=1;cnt[a,'end']+=1;cnt[c,'end']+=1
 assert all(cnt[a,'central']==6 and cnt[a,'end']==12 for a in ng)
 print(L,N,len(t),len(pairs),len(chains),'all tetra/triple/bond/neighbor and chain role counts PASS')
