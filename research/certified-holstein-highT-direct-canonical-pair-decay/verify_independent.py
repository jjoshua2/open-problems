# Independent marked-real-walk decomposition and exact CAR graded shuffle check.
from collections import Counter,defaultdict,deque
from itertools import product,combinations_with_replacement,permutations
from fractions import Fraction as F
from math import factorial,comb
def audit_graph(n,edges,starts,ends,mmax):
    directed=[(x,y)for a,b in edges for x,y in ((a,b),(b,a))]
    z=max(sum(x==a for x,y in directed)for a in range(n))
    required=Counter(starts);required.subtract(ends)
    marked=set(starts+ends);assert not set(starts)&set(ends)
    graph={a:[]for a in range(n)}
    for i,(a,b)in enumerate(directed):graph[a].append(b)
    dist={}
    for a in starts:
        d={a:0};q=deque([a])
        while q:
            v=q.popleft()
            for b in graph[v]:
                if b not in d:d[b]=d[v]+1;q.append(b)
        for b in ends:dist[a,b]=d[b]
    D=min(dist.values())
    seen_pairs=set();disconnected=[];total=0
    for m in range(2,mmax+1):
        count=0
        for es in combinations_with_replacement(range(len(directed)),m):
            div=Counter();adj=defaultdict(set)
            for i in es:
                a,b=directed[i];div[a]+=1;div[b]-=1;adj[a].add(b);adj[b].add(a)
            if any(div[a]!=required[a]for a in range(n)):continue
            left=set(adj);components=[]
            while left:
                stack=[left.pop()];C=set(stack)
                while stack:
                    for b in adj[stack.pop()]-C:C.add(b);left.discard(b);stack.append(b)
                components.append(C)
            if any(not(C&marked)for C in components):continue
            assert marked<=set(adj) and len(components)in (1,2)
            pairs=[]
            for C in components:
                A=sorted(x for x in starts if x in C);B=sorted(x for x in ends if x in C)
                assert len(A)==len(B)>0
                # Build actual augmented multigraph. Distinguish artificial arcs by tag.
                arcs=[(a,b,0)for i in es for a,b in (directed[i],)if a in C]
                arcs+= [(b,a,1)for a,b in zip(A,B)]
                ports=defaultdict(list)
                for j,(a,b,t)in enumerate(arcs):ports[a].append(j)
                assert Counter(a for a,b,t in arcs)==Counter(b for a,b,t in arcs)
                # Hierholzer using fixed edge IDs and choosing a deterministic origin.
                stack=[(min(C),None)];walk=[]
                while stack:
                    a,last=stack[-1]
                    if ports[a]:
                        j=ports[a].pop();stack.append((arcs[j][1],j))
                    else:
                        stack.pop()
                        if last is not None:walk.append(last)
                circuit=list(reversed(walk));assert len(circuit)==len(arcs) and len(set(circuit))==len(arcs)
                assert all(arcs[x][1]==arcs[y][0]for x,y in zip(circuit,circuit[1:]+circuit[:1]))
                i=next(i for i,j in enumerate(circuit)if arcs[j][2]);cycle=circuit[i+1:]+circuit[:i+1]
                path=[]
                for j in cycle:
                    a,b,t=arcs[j]
                    if not t:
                        if path:assert path[-1]==a;path.append(b)
                        else:path=[a,b]
                    else:
                        assert len(path)-1>=D and path[0]in A and path[-1]in B
                        pairs.append(tuple(path));path=[]
                assert not path
            assert len(pairs)==2
            pairs.sort(key=lambda p:(starts.index(p[0]),p))
            assert tuple(p[0]for p in pairs)==starts and Counter(p[-1]for p in pairs)==Counter(ends)
            assert Counter((a,b)for p in pairs for a,b in zip(p,p[1:]))==Counter(directed[i]for i in es)
            key=tuple(pairs);assert key not in seen_pairs;seen_pairs.add(key)
            count+=1
            if len(components)==2:disconnected.append((es,pairs))
        total+=count
    assert total==len(seen_pairs)
    if disconnected:
        print('disconnected explicit walks',[(tuple(directed[i]for i in es),p)for es,p in disconnected[:5]])
    print('independent Euler encode/decode',n,starts,ends,D,'multisets',total,'disconnected',len(disconnected))
    return total,len(disconnected)
assert audit_graph(4,[(0,1),(1,2),(2,3),(3,0)],(0,0),(2,2),6)==(15,0)
assert audit_graph(6,[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)],(0,3),(2,5),6)==(14,5)
# Extra controls one shared creation or annihilation location, and reverse mark assignment.
assert audit_graph(5,[(0,1),(1,2),(2,3),(3,4)],(0,0),(3,4),7)[1]==0
assert audit_graph(5,[(0,1),(1,2),(2,3),(3,4)],(0,1),(4,4),7)[1]==0
audit_graph(5,[(0,1),(1,2),(2,3),(3,4),(4,0),(1,3)],(3,0),(1,4),6)
# Exact CAR in spin-interleaved mode basis. All spin-summed directed hops B.
def act(x,mode,create):
    if ((x>>mode)&1)==create:return None
    return x^(1<<mode),(-1 if (x&((1<<mode)-1)).bit_count()%2 else 1)
def apply_mono(x,ops):
    s=1
    for mode,cre in ops:
        out=act(x,mode,cre)
        if out is None:return None
        x,v=out;s*=v
    return x,s
def counts(x,n):return tuple(sum((x>>(2*i+j))&1 for i in range(n))for j in (0,1))
def apply_hop(d,a,b):
    o=Counter()
    for x,s in d.items():
        for j in (0,1):
            y=apply_mono(x,[(2*a+j,0),(2*b+j,1)])
            if y is not None:o[y[0]]+=s*y[1]
    return {x:s for x,s in o.items()if s}
def trace_poly(n,marks,words):
    out=Counter()
    for x in range(1<<(2*n)):
        if marks:
            m=apply_mono(x,marks)
            if m is None:continue
            v={m[0]:m[1]}
        else:v={x:1}
        # right-to-left real word action. All permutations count time-order shuffles.
        for a,b in words:
            v=apply_hop(v,a,b)
            if not v:break
        if x in v:out[counts(x,n)]+=v[x]
    return out
def shuffled(n,marks,es):
    out=Counter()
    for w in set(permutations(es)):
        for k,v in trace_poly(n,marks,w).items():out[k]+=v
    return {k:v for k,v in out.items()if v}
# Full chain of six sites. Two disconnected marked components with nontrivial
# interleaved four-operator CAR ordering, plus a neutral outside component.
# M = c†0u c†4d c1u c5d; apply right to left.
M=[(11,0),(2,0),(9,1),(0,1)]
es=((0,1),(4,5),(2,3),(3,2))
full=shuffled(6,M,es)
P=(0,1,4,5);outside=(2,3)
remap={2*p+s:2*i+s for i,p in enumerate(P)for s in (0,1)}
smallM=[(remap[j],c)for j,c in M]
a=shuffled(4,smallM,((0,1),(2,3)))
b=shuffled(2,[],((0,1),(1,0)))
conv=Counter()
for i,x in a.items():
    for j,y in b.items():conv[tuple(u+v for u,v in zip(i,j))]+=comb(4,2)*x*y
assert full=={k:v for k,v in conv.items()if v}
assert full and any(v<0 for v in full.values())
# Separately split two marked components: one odd exchange sign between
# interleaved creation/annihilation factors. The grouped support preserves it.
au=shuffled(2,[(2,0),(0,1)],((0,1),))
ad=shuffled(2,[(3,0),(1,1)],((0,1),))
conv2=Counter()
for i,x in au.items():
    for j,y in ad.items():conv2[tuple(u+v for u,v in zip(i,j))]-=2*x*y
assert a=={k:v for k,v in conv2.items()if v}
print('all fixed-species actual CAR trace/shuffle sectors PASS',len(full),'negative',sum(v<0 for v in full.values()))
# Fixed-range channel row sum finite: exact rational upper geometric moments.
# S_j=sum_{l>=1} l^j q^l, via binomial recurrence.
for dim in (1,2,3):
    Q=F(283,300);q=Q*Q
    moments=[q/(1-q)]
    # (1-q) S_j = q + q sum_{k<j} comb(j,k) S_k.
    for j in range(1,dim+1):
        moments.append(q*(1+sum(comb(j,k)*moments[k]for k in range(j)))/(1-q))
    for R in (0,1,2):
        a=4*R+1
        tail=sum(comb(dim,j)*a**(dim-j)*2**j*moments[j]for j in range(dim+1))/(1-Q)**2
        C=1 # homogeneous coefficient scale C² multiply later
        bound=a**dim+tail
        assert bound>0
        print('uniform row-sum coefficient for radius/dim',R,dim,float(bound))
assert F(283,200)**2>2 and all(F(z)*F(283,200)/T==F(283,300)for z,T in ((2,3),(4,6),(6,9)))
assert F(4)*F(283,200)/5>1
print('exact high-T thresholds and tail',float(F(283,300)**128/(1-F(283,300))**2))
