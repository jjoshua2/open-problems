# Independent checkerboard transfer of audited local pyrochlore spectral certificates.
# Build literal site neighbor graph from parity diagonal rule; discover tetra K4 as cliques.
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
W,U,V=1364,438,200
for L in (6,8,10,12,16):
    pts=list(product(range(L),repeat=2));N=len(pts)
    def move(p,d):return ((p[0]+d[0])%L,(p[1]+d[1])%L)
    adj={}
    for p in pts:
        diag=1 if sum(p)%2==0 else -1
        ds=[(1,0),(-1,0),(0,1),(0,-1),(1,diag),(-1,-diag)]
        adj[p]={move(p,d)for d in ds}
        assert len(adj[p])==6
    assert all(p in adj[q]for p in pts for q in adj[p])
    E={frozenset((p,q))for p in pts for q in adj[p]};assert len(E)==3*N
    tets={frozenset((p,)+t)for p in pts for t in combinations(adj[p],3)if all(b in adj[a]for a,b in combinations(t,2))}
    assert len(tets)==N//2
    own={p:[t for t in tets if p in t]for p in pts};assert all(len(z)==2 for z in own.values())
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    # Build hourglass and count scaled weights literally.
    half=Counter();hs={}
    for p in pts:
        a,b=own[p];assert a&b=={p}
        hs[p]=Counter({frozenset(e):(4 if p in e else 2)for t in (a,b)for e in combinations(t,2)})
        half.update(hs[p])
    assert half==Counter({e:12 for e in E})
    # Canonical labeled abstract clusters to compare EXACT declared weighted matrices.
    qcanonical=Counter({frozenset((i,j)):W for i,j in combinations(range(4),2)})
    for i in range(4):
        arm=list(range(4+3*i,7+3*i))
        qcanonical.update({frozenset((i,j)):U for j in arm})
        qcanonical.update({frozenset(e):V for e in combinations(arm,2)})
    tcanonical=Counter({frozenset((i,j)):6+2*((i<3)+(j<3))for i,j in combinations(range(4),2)})
    for i in range(3):
        arm=list(range(4+3*i,7+3*i))
        tcanonical.update({frozenset((i,j)):4 for j in arm})
        tcanonical.update({frozenset(e):2 for e in combinations(arm,2)})
    triple_total=Counter();quad_total=Counter();nt=0;nq=0
    omitted3=Counter();omitted4=Counter()
    for t in tets:
        ctr=sorted(t)
        outer={p:sorted(next(z for z in own[p]if z!=t)-{p})for p in ctr}
        for p,a in outer.items():
            assert len(a)==3 and not(t&set(a))
        assert len(set().union(t,*map(set,outer.values())))==16
        # Check declared local edges are identical after canonical relabel, including weights.
        G=Counter({frozenset(e):W for e in combinations(ctr,2)})
        label={p:i for i,p in enumerate(ctr)}
        for i,p in enumerate(ctr):
            o=outer[p];label.update({q:4+3*i+j for j,q in enumerate(o)})
            G.update({frozenset((p,q)):U for q in o})
            G.update({frozenset(e):V for e in combinations(o,2)})
        assert len(G)==30 and len(label)==16 and set(G)<=E
        can=Counter({frozenset(label[x]for x in e):w for e,w in G.items()})
        assert can==qcanonical
        omitted4[len({e for e in combinations(label,2)if frozenset(e) in E and frozenset(e) not in G})]+=1
        quad_total.update(G);nq+=1
        for drop in ctr:
            chosen=[p for p in ctr if p!=drop];order=chosen+[drop]
            label={p:i for i,p in enumerate(order)}
            H=sum((hs[p]for p in chosen),Counter())
            for i,p in enumerate(chosen):
                label.update({q:4+3*i+j for j,q in enumerate(outer[p])})
            assert len(H)==24 and len(label)==13 and set(H)<=E
            can=Counter({frozenset(label[x]for x in e):w for e,w in H.items()})
            assert can==tcanonical
            omitted3[len({e for e in combinations(label,2)if frozenset(e) in E and frozenset(e) not in H})]+=1
            triple_total.update(H);nt+=1
    assert nq==N//2 and nt==2*N
    assert quad_total==Counter({e:2640 for e in E}) and triple_total==Counter({e:72 for e in E})
    assert omitted3=={2:2*N} and omitted4=={4:N//2}
    # Closed loop nonwin incidence, construct four axial cycles around uncrossed squares.
    role=Counter()
    for p in pts:
        if sum(p)%2==0:continue
        c=[move(p,d)for d in ((0,0),(1,0),(1,1),(0,1))]
        arms=[];G={}
        for i in range(4):
            a,b=c[i],c[(i+1)%4]
            tet,=set(own[a])&set(own[b])
            o=tet-{a,b};assert len(o)==2 and not(set(c)&o) and all(not(z&o)for z in arms);arms.append(o)
            G[frozenset((a,b))]=0
            G[frozenset(o)]=2
            for x,y in product((a,b),o):G[frozenset((x,y))]=1
        assert len(G)==24 and set(G)<=E
        for e,k in G.items():role[e,k]+=1
    for e in E:
        a,b=tuple(e);axial=(a[0]==b[0] or a[1]==b[1])
        assert tuple(role[e,k]for k in range(3))==((1,2,1)if axial else (0,4,0))
    print('literal site clique and declared matrix equality',L,N,'triples',nt,'quads',nq,'extra omitted bonds',omitted3,omitted4,'loop roles PASS')
assert F(-3293,2000)>F(-413,250)>F(-333,200)
print('exact transfer gains',F(-413,250)-F(-333,200),F(-3293,2000)-F(-333,200),'raw',4*F(-3293,2000))
