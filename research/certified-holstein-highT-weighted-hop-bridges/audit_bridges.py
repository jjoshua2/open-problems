from itertools import product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial
# Independent literal small chains; truncate each directed multiplicity at 2.
# All component/root/bridge identities checked, not relying on author path encoder.
def check(L,periodic,b,marks):
    M=L if periodic else L-1
    x=F(3,4);good=proper=full=0;groups=defaultdict(F);flows=defaultdict(set);sup_by_ell=defaultdict(set)
    for counts in product(product(range(3),repeat=2),repeat=M):
        occ=tuple(i for i,(a,c)in enumerate(counts)if a+c)
        f=tuple(a-c for a,c in counts)
        div=tuple((f[i]if i<M else 0)-(f[i-1]if i>0 else f[-1]if periodic else 0)for i in range(L))
        if div!=b:continue
        adj=defaultdict(set)
        for i in occ:
            j=(i+1)%L;adj[i].add(j);adj[j].add(i)
        rem=set(adj);components=[]
        while rem:
            u=next(iter(rem));S={u};todo=[u]
            while todo:
                for v in adj[todo.pop()]-S:S.add(v);todo.append(v)
            rem-=S;components.append(S)
        if any(not S.intersection(marks)for S in components):continue
        good+=1
        weight=F(1)
        for a,c in counts:weight*=x**(a+c)/factorial(a)/factorial(c)
        if periodic and len(occ)==L:
            full+=1;k=f[-1]
            assert f==tuple(k+sum(b[:i+1])for i in range(L))
            groups[occ,k]+=weight;flows[occ,k].add(f)
        else:
            proper+=1
            # force a zero on absent bridge, then recover f by discrete divergence.
            if periodic:
                e=next(i for i in range(M)if i not in occ);r=[None]*L;r[e]=0
                for j in range(1,L):
                    i=(e+j)%L;r[i]=r[(i-1)%L]+b[i]
            else:r=[sum(b[:i+1])for i in range(M)]
            assert tuple(r)==f
            groups[occ,None]+=weight;flows[occ,None].add(f)
            sup_by_ell[len(occ)].add(occ)
    # Full independent product factorial identity for each counted support and reference flow.
    for key,v in groups.items():
        occ,k=key;assert len(flows[key])==1
        f=next(iter(flows[key]));q=F(1)
        for i in occ:q*=sum(x**(a+c)/factorial(a)/factorial(c)for a,c in product(range(3),repeat=2)if a+c>0 and a-c==f[i])
        assert q==v
    assert all(len(s)<=(ell+1)**(2*len(marks))for ell,s in sup_by_ell.items())
    print(L,periodic,b,sorted(marks),'literal multisets',good,'proper/full',proper,full,'supports-flow groups',len(groups))
for L,periodic in ((4,False),(5,False),(3,True),(4,True),(5,True)):
    check(L,periodic,tuple([1]+[0]*(L-2)+[-1]),{0,L-1})
    check(L,periodic,tuple([2]+[0]*(L-2)+[-2]),{0,L-1})
    check(L,periodic,(0,)*L,{0,L-1}) # species-balanced-total but spin marked
    if L>=4:check(L,periodic,tuple([1,-1,1]+[0]*(L-4)+[-1]),{0,1,2,L-1})
print('independent actual directed chain support/bridge/full-cycle weight factorization PASS')
