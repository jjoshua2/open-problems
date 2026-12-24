"""Exact finite-kagome embedding check for LTS #344906."""
import run
from itertools import product
from collections import Counter

def check(c,L):
    m=2*L
    def red(p): return p[0]%m,p[1]%m
    sites={p for p in product(range(m),repeat=2) if run.is_site(p)}
    assert len(sites)==3*L*L
    bonds={tuple(sorted((p,red(q)))) for p in sites for q in run.incident(p)}
    # NetKet offsets a1/2,a2/2,(a1+a2)/2, square primitive cells.
    assert len(bonds)==6*L*L and all(a!=b for a,b in bonds)
    assert all(len({red(q) for q in run.incident(p)})==4 for p in sites)
    def nbr(p):return {b if a==p else a for a,b in bonds if p in (a,b)}
    ng={p:set() for p in sites}
    for a,b in bonds: ng[a].add(b); ng[b].add(a)
    assert all(ng[p]=={red(q) for q in run.incident(p)} for p in sites)
    for A in run.PG:
        # finite point group is well-defined and preserves every bond
        assert {red(run.ap(A,p)) for p in sites}==sites
        assert {tuple(sorted(red(run.ap(A,p)) for p in e)) for e in bonds}==bonds
        for S in c['sites']:
            P=[red(run.ap(A,tuple(p))) for p in S]
            assert len(P)==len(set(P))
        for key in ['triples','quintuples']:
            for T,v in c[key]:
                T=[run.ap(A,tuple(p)) for p in T]
                W=set(T)
                for p in T:W.update(run.incident(p))
                # check all support sites and incident edge endpoints used in
                # exact local commutator identities are distinct modulo torus.
                assert len({red(p) for p in W})==len(W),(L,key,T)
                for i,p in enumerate(T):
                    assert ng[red(p)]=={red(q) for q in run.incident(p)}
                    for q in T[:i]:
                        assert ((red(q) in ng[red(p)])==(run.d2(p,q)==1))
    print(f"L={L} N={3*L*L}: exact bonds, all rotations/cluster embeddings, all triple/quintuple supports and incident graph PASS")

if __name__=='__main__':
    C=run.decode()
    for L in [6,8,10,12,14,16,18,20,24,28]:check(C,L)
