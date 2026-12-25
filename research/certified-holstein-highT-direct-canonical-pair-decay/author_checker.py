from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from collections import deque
def validate(vertices,undirected,starts,ends,mmax):
    ed=tuple((a,b) for a,b in undirected for a,b in ((a,b),(b,a)))
    adj={i:[] for i in vertices}
    for k,(a,b) in enumerate(ed):adj[a].append((b,k))
    div=Counter(starts);div.subtract(ends)
    marks=set(starts+ends)
    def paths(root,ell):
        if ell==0:return [(root,())]
        arr=[(root,())]
        for _ in range(ell):
            arr=[(b,p+(k,)) for a,p in arr for b,k in adj[a]]
        return arr
    wp=[{l:paths(a,l) for l in range(1,mmax)} for a in starts]
    total=disconnected=0
    for m in range(2,mmax+1):
        direct=set()
        for es in combinations_with_replacement(range(len(ed)),m):
            net=Counter()
            G=defaultdict(set)
            for k in es:
                a,b=ed[k];net[a]+=1;net[b]-=1;G[a].add(b);G[b].add(a)
            if any(net[i]!=div[i] for i in vertices):continue
            todo=set(G);components=[]
            while todo:
                q=[todo.pop()];seen=set(q)
                while q:
                    a=q.pop()
                    for b in G[a]:
                        if b not in seen:seen.add(b);todo.discard(b);q.append(b)
                components.append(seen)
            if any(not (C&marks) for C in components):continue
            assert all(sum(div[i] for i in C)==0 for C in components)
            if len(components)>1:disconnected+=1
            direct.add(es)
        encoded=set()
        for l in range(1,m):
            for (e1,w1),(e2,w2) in product(wp[0][l],wp[1][m-l]):
                if Counter((e1,e2))==Counter(ends):
                    encoded.add(tuple(sorted(w1+w2)))
        assert direct==encoded,(m,len(direct),len(encoded))
        total+=len(direct)
    print('exact enumeration',vertices,starts,ends,'total',total,'disconnected',disconnected)
    return disconnected
# Onsite pair transfer, winding allowed on ring. Distinct-site bond pair has
# two genuinely disconnected marked hopping paths on ladder, so single-
# component-only count fails.
assert validate(tuple(range(4)),[(0,1),(1,2),(2,3),(3,0)],(0,0),(2,2),6)==0
assert validate(tuple(range(6)),[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)],(0,3),(2,5),6)>0
for name,z,T,norm in [('chain',2,F(3),F(283,200)),('square',4,F(6),F(283,200)),('cubic',6,F(9),F(283,200))]:
    Q=z*norm/T
    assert norm*norm>2 and Q<1
    for d in (1,2,4,16,32,64,128):
        tail=Q**d/(1-Q)
        assert tail-Q**(d+1)/(1-Q)==Q**d
        bound=tail*tail
        assert bound>0
    print(name,'T=',T,'Q=',Q,'d=64 onsite bound=',float(Q**128/(1-Q)**2))
assert 4*F(283,200)/5>1
print('all exact checks pass')
