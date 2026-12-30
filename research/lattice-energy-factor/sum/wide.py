"""Pyrochlore pair states with a doubled (2x2x2, 32-site) cell on larger boxes.
python wide.py box start steps samples seconds [out]   box: 4x4x4 (primitive) or c2x2x2 (cubic); start: hex | chain | file.npz
f depends on the pair up to translations of the doubled cell.  Saves f and the walkers, so a file can be continued or measured."""
import sys, os, itertools, time, numpy as np; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pair, opt
from hexagon_start import PAIRS
PRIM=np.array(((0.,.5,.5),(.5,0.,.5),(.5,.5,0.)))
class Box:
    def __init__(s,name):
        s.cubic=name[0]=='c'; s.ext=tuple(map(int,name.lstrip('c').split('x'))); s.kind='pyrochlore-cubic' if s.cubic else 'pyrochlore'; s.N,s.b,s.cells,s.nb=opt.cluster(s.kind,s.ext)
        A,T,_=opt.GEOM[s.kind]; s.pos=np.array([np.array(c)@np.array(A)+np.array(t) for c in s.cells for t in T]); s.L=np.array(s.ext)[:,None]*np.array(A); s.Li=np.linalg.inv(s.L); s.ix={s.key(p):i for i,p in enumerate(s.pos)}
        s.prim=np.rint((s.pos-s.pos[np.arange(s.N)//4*4])@np.eye(3)*4).astype(int); s.n=np.rint(s.pos[np.arange(s.N)//4*4]@np.linalg.inv(PRIM)).astype(int)
        up=[(i,j) for i,j in s.b if i//4==j//4]; dn=[(i,j) for i,j in s.b if i//4!=j//4]; s.adj={i:set() for i in range(s.N)}
        for i,j in dn: s.adj[i].add(j); s.adj[j].add(i)
        s.tet=sorted({tuple(sorted({i}|s.adj[i],key=lambda t:t%4)) for i in range(s.N)}); s.of={i:t for t,q in enumerate(s.tet) for i in q}
    def key(s,p): f=p@s.Li; f=f-np.floor(f+1e-7); return tuple(np.rint(f@s.L*8).astype(int))
    def shift(s,v): return np.array([s.ix[s.key(p+v)] for p in s.pos])
    def classes(s,m=2):
        group={tuple(range(s.N))}; todo=list(group); gens=[s.shift(m*a) for a in PRIM]
        while todo:
            g=np.array(todo.pop())
            for h in gens:
                k=tuple(h[g]); 
                if k not in group: group.add(k); todo.append(k)
        code=np.full((s.N,s.N),s.N**2)
        for g in group: p=np.array(g); code=np.minimum(code,p[:,None]*s.N+p[None]); code=np.minimum(code,p[None]*s.N+p[:,None])
        return np.unique(code,return_inverse=True)[1].reshape(s.N,s.N).astype(np.int32),len(group)
    def hexagons(s):
        out=set()
        def walk(p):
            if len(p)==6:
                if p[0]//4==p[-1]//4 and len({i//4 for i in p})==3 and len({s.of[i] for i in p})==3: out.add(frozenset(frozenset(p[k:k+2]) for k in (0,2,4)))
                return
            for i in (s.adj[p[-1]] if len(p)%2 else [4*(p[-1]//4)+k for k in range(4) if k!=p[-1]%4]):
                if i not in p: walk(p+[i])
        for i in range(s.N): walk([i])
        return out
    def pattern(s):
        """choice of pairing on each 'down' tetrahedron, doubled cell, most hexagons with three dimers"""
        u=[tuple(s.n[t[0]]%2) for t in s.tet]; U=sorted(set(u)); H=[[(U.index(u[s.of[min(d)]]),[k for k,p in enumerate(PAIRS) if tuple(sorted(i%4 for i in d)) in p][0]) for d in h] for h in s.hexagons()]
        T=np.array([[a for a,_ in h] for h in H]); C=np.array([[c for _,c in h] for h in H]); P=np.array(list(itertools.product(range(3),repeat=8))); n=(P[:,T]==C[None]).all(2).sum(1); b=int(n.argmax())
        print(f'{s.N} sites, {len(H)} hexagons, doubled pattern carries {n[b]} with three dimers, one-cell pattern {n[0]}',flush=True); return [int(P[b][U.index(q)]) for q in u]
def cut(B,cls,R):
    """drop pairs further apart than R: class -1, which reads the last parameter, a zero that is never updated"""
    if R>9: return cls,cls.max()+1
    sh=np.array(list(itertools.product((-1,0,1),repeat=3)))@B.L; r=np.min([np.linalg.norm(B.pos[None]-B.pos[:,None]+v,axis=2) for v in sh],0); far=(r>R)|(r<1e-9); u,c=np.unique(cls[~far],return_inverse=True); out=np.full(cls.shape,-1,np.int32); out[~far]=c; return out,len(u)+1
def bin_(cls,f,K):
    k=cls>=0; v=np.bincount(cls[k],f[k],K)/np.maximum(np.bincount(cls[k],minlength=K),1); return v
def start(B,cls,ch,r):
    N=B.N; K=cls.max()+1+(cls.min()<0); f=np.zeros((N,N))
    for i,j in B.b: f[i,j]=f[j,i]=.15
    for t,q in enumerate(B.tet):
        for a,d in PAIRS[ch[t]]: f[q[a],q[d]]=f[q[d],q[a]]=1.
    v=bin_(cls,f,K)+.02*r.standard_normal(K)
    if cls.min()<0: v[-1]=0
    return v
if __name__=='__main__':
    box,kind,steps,S,maxt=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]); B=Box(box); m=1 if kind=='one' else 2; cls,ng=B.classes(m); cls,K=cut(B,cls,float(os.environ.get('RMAX',99))); r=np.random.default_rng(4); x=None; c=pair.Cell(B.N,B.b,1.,np.zeros((B.N,B.N)))
    if kind.endswith('.npz'): z=np.load(kind); v=bin_(cls,z['f'].astype(float),K); x=z['x']; out=kind
    else: v=start(B,cls,B.pattern() if kind=='hex' else [0]*len(B.tet),r); out=f'pairs/wide_{box}_{kind}.npz'
    if len(sys.argv)>6: out=sys.argv[6]
    print(box,kind,K,'parameters',ng,'translations',flush=True); v,x,h=opt.optimise(c,cls,v,steps,S,seed=int(time.time())%9973,x=x,log=15,maxt=maxt,rate=float(os.environ.get('RATE',.05))); c.f=np.ascontiguousarray(v[cls]); y,o,a,_=c.run(np.concatenate([x]*2),pair.HOST,99,40,60,2,0,mode=0); e=pair.mean_se(o[...,0]); print(out,'host %.5f(%.5f)'%(e[0]/B.N,e[1]/B.N),flush=True); np.savez(out,f=c.f.astype(np.float32),x=x,hist=h,box=box)
