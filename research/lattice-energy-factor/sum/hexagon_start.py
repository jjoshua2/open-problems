"""Does a bond pattern with a doubled cell beat the one-cell pattern on 64-site pyrochlore?
Dimers sit on one kind of tetrahedron; among all patterns with 2x2x2 period take the one with most 3-dimer hexagons (the published pattern), then fit the pair function.
python hexagon_start.py start steps samples       start = hex | chain | rand"""
import os, sys, itertools, time, numpy as np; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pair, opt
PAIRS=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
def geometry(ext):
    N,b,cells,nb=opt.cluster('pyrochlore',ext); up=[(i,j) for i,j in b if i//4==j//4]; dn=[(i,j) for i,j in b if i//4!=j//4]
    adj={i:set() for i in range(N)}
    for i,j in dn: adj[i].add(j); adj[j].add(i)
    tet=sorted({tuple(sorted({i}|adj[i],key=lambda s:s%4)) for i in range(N)}); of={s:t for t,q in enumerate(tet) for s in q}
    ua={i:[4*(i//4)+k for k in range(4) if k!=i%4] for i in range(N)}; hexs=set()
    def walk(p):
        if len(p)==6:
            if p[0] in ua[p[-1]] and len({s//4 for s in p})==3 and len({of[s] for s in p})==3: hexs.add(frozenset(frozenset(p[k:k+2]) for k in (0,2,4)))
            return
        for s in (adj[p[-1]] if len(p)%2 else ua[p[-1]]):
            if s not in p: walk(p+[s])
    for i in range(N): walk([i])
    return N,b,cells,nb,tet,of,hexs
def best_pattern(ext):
    N,b,cells,nb,tet,of,hexs=geometry(ext); cls=[tuple(c%2 for c in cells[t[0]//4]) for t in tet]; u=sorted(set(cls)); H=[[(of[min(d)],tuple(sorted(s%4 for s in d))) for d in h] for h in hexs]; best=(-1,None)
    for p in itertools.product(range(3),repeat=len(u)):
        ch=[p[u.index(c)] for c in cls]; n=sum(all(q in PAIRS[ch[t]] for t,q in h) for h in H)
        if n>best[0]: best=(n,ch)
    same=[sum(all(q in PAIRS[0] for t,q in h) for h in H)]
    print(f'{len(hexs)} hexagons, best doubled pattern has {best[0]} with three dimers, one-cell pattern {same[0]}',flush=True); return N,b,cells,nb,tet,best[1]
if __name__=='__main__':
    ext=(2,2,4); kind,steps,S=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); N,b,cells,nb,tet,ch=best_pattern(ext); sup=(2,2,2); cls=opt.classes(cells,ext,nb,sup); K=cls.max()+1; r=np.random.default_rng(4)
    if kind=='chain': ch=[0]*len(tet)
    c=pair.Cell(N,b,1.,np.zeros((N,N)))
    if kind=='rand': v=opt.start_f(c,cls,4)
    else:
        f=np.zeros((N,N)); 
        for i,j in b: f[i,j]=f[j,i]=.15
        for t,q in enumerate(tet):
            for a,d in PAIRS[ch[t]]: f[q[a],q[d]]=f[q[d],q[a]]=1.
        v=np.bincount(cls.ravel(),f.ravel(),K)/np.bincount(cls.ravel(),minlength=K); v+=.02*r.standard_normal(K)
    print(kind,K,'parameters',flush=True); v,x,h=opt.optimise(c,cls,v,steps,S,seed=4,log=max(1,steps//6),maxt=float(sys.argv[4]) if len(sys.argv)>4 else 1e9); c.f=np.ascontiguousarray(v[cls])
    x,o,a,_=c.run(np.concatenate([x]*2),pair.HOST,99,60,200,2,0,mode=0); print(kind,'final host energy %.5f(%.5f)'%tuple(q/N for q in pair.mean_se(o[...,0])),flush=True); np.savez(f'pairs/pyro64_{kind}.npz',f=c.f,x=x,hist=h,kind='pyrochlore',ext=ext,sup=sup)
