"""Independent check of lower/hexagon19_*.json: own symmetry group, own average test, own sparse eigenvalue
(Lanczos, not a proof). Shares no code with lower/. Usage: python eigenvalue19.py ../lower/hexagon19_J2_0.json"""
import json, sys, itertools
from collections import defaultdict
import numpy as np
d=json.load(open(sys.argv[1])); sites=[tuple(p) for p in d['sites']]; D=d['D']; J2=eval(d['J2']); n=len(sites)
rot=lambda p:(-p[1],p[0]+p[1]); mir=lambda p:(p[1],p[0])        # 60 degrees and a mirror, in lattice coordinates
def images(p):
    for q in (p,mir(p)):
        for _ in range(6): yield q; q=rot(q)
group=list(zip(*[list(images(p)) for p in sites])); assert all(set(g)==set(sites) for g in group)
index={p:i for i,p in enumerate(sites)}; group=[[index[p] for p in g] for g in group]
norm=lambda t: tuple(sorted(tuple(sorted(b)) for b in t))
terms=defaultdict(int)
for w,*bonds in d['weights']:
    for t in {norm([[g[i] for i in b] for b in bonds]) for g in group}: terms[t]+=w
# average over translations and the point group: name each term by its smallest image
def name(t):
    best=None
    pts=[list(images(sites[i])) for b in t for i in b]
    for k in range(12):
        q=[p[k] for p in pts]; o=min(q); q=[(x-o[0],y-o[1]) for x,y in q]
        c=norm([q[i:i+2] for i in range(0,len(q),2)]); best=c if best is None or c<best else best
    return best
tot=defaultdict(int)
for t,w in terms.items(): tot[name(t)]+=w
near=name([[index[0,0],index[0,1]]]); second=name([[index[0,0],index[1,1]]])
want={near:3*D,second:3*D*J2}
assert all(v==want.get(k,0) for k,v in tot.items()) and tot[near]==3*D, 'average is wrong'
print(len(terms),'terms,',len(tot),'classes; average is the Hamiltonian')
basis=np.array([sum(1<<i for i in c) for c in itertools.combinations(range(n),n//2)]); basis.sort()
where=np.full(1<<n,-1,np.int32); where[basis]=np.arange(len(basis))
def swap(x,i,j): b=((x>>i)^(x>>j))&1; return x^((b<<i)|(b<<j))
perm=defaultdict(float); const=0.              # S.S = P/2 - 1/4, P the exchange of two spins
for t,w in terms.items():
    if len(t)==1: perm[t]+=w/2; const-=w/4
    else: perm[t]+=w/4; perm[t[:1]]-=w/8; perm[t[1:]]-=w/8; const+=w/16
ops=[]
for t,w in perm.items():
    x=basis
    for i,j in t: x=swap(x,i,j)
    ops.append((w/D,where[x]))
def mul(v):
    r=const/D*v
    for w,p in ops: r+=w*v[p]
    return r
# plain Lanczos from a random start; the lowest Ritz value falls towards the lowest eigenvalue
v=np.random.default_rng(1).normal(size=len(basis)); v/=np.linalg.norm(v); u=0*v; al=[]; be=[]; old=0.
for k in range(1,1001):
    r=mul(v); al.append(v@r); r-=al[-1]*v+(be[-1]*u if be else 0); be.append(np.linalg.norm(r)); u,v=v,r/be[-1]
    if k%10==0:
        w,y=np.linalg.eigh(np.diag(al)+np.diag(be[:-1],1)+np.diag(be[:-1],-1)); e=w[0]; res=be[-1]*abs(y[-1,0])
        if k%50==0: print(k,e,'residual',res,flush=True)
        if res<1e-5 and abs(e-old)<1e-9: break
        old=e
bound=float(d['bound']); print('lowest eigenvalue',e,'residual',res,' certified bound',d['bound'],' slack',e-bound); assert e>bound and res<1e-5
