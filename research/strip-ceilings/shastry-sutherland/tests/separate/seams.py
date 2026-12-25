"""The seam program for densities that are not singlets: state vectors of 24 spins (total spin 0, 1, 2, 3 on the edge of a strip), gates applied one after the other, bonds from the definition of the lattice.
python seams.py SEED fitted|random v I N: share I of N of the state vectors (32 vectors, 9 s each); ... p: the program (30 s); ... sum: compares the results"""
import sys,time,json; from own import *; t0=time.time(); seed=int(sys.argv[1]); kind=sys.argv[2]; part=sys.argv[3]; rng=np.random.default_rng(seed); m=load(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True); g=.68
if part=='sum':
    import glob; v=[json.load(open(f)) for f in glob.glob(os.path.join(OUT,f'seams_{seed}_{kind}_v*.json'))]; p=json.load(open(os.path.join(OUT,f'seams_{seed}_{kind}_p.json'))); v=[sum(x[i] for x in v) for i in (0,1)]
    print('state vectors: inside %.14f between %.14f'%tuple(v)); print('program:       inside %.14f between %.14f'%tuple(p[:2])); assert max(abs(v[i]-p[i]) for i in (0,1))<1e-12; print('they agree'); sys.exit()
def lower(v,n):
    out=np.zeros_like(v); s=np.arange(2**n)
    for k in range(n): u=s[(s>>k&1)==1]; np.add.at(out,u^(1<<k),v[u])
    return out
def raise_(v,n):
    out=np.zeros_like(v); s=np.arange(2**n)
    for k in range(n): u=s[(s>>k&1)==0]; np.add.at(out,u|(1<<k),v[u])
    return out
def multiplet(n,J2,rng):
    """random multiplet of total spin J (doubled J2) of n spins: {M (doubled): vector}"""
    up=np.array([bin(s).count('1') for s in range(2**n)]); v=np.where(2*up-n==J2,rng.standard_normal(2**n),0.)
    for _ in range(3):
        for K2 in range(J2+2,n+1,2): v=v-lower(raise_(v,n),n)/((K2/2)*(K2/2+1)-(J2/2)*(J2/2+1))          # S-S+ is K(K+1)-J(J+1) on total spin K: removes K, keeps J
        v/=np.linalg.norm(v)
    assert np.abs(raise_(v,n)).max()<1e-10,np.abs(raise_(v,n)).max(); out={}
    for M in range(J2,-J2-1,-2): out[M]=v; w=lower(v,n); v=w/np.linalg.norm(w) if M>-J2 else None
    return out
def gates():
    if kind=='fitted': return m.gate(m.GATES[0]),m.gate(m.GATES[1])
    r=np.random.default_rng(99); return m.gate(.5*r.standard_normal(len(m.GATES[0]))),m.gate(.5*r.standard_normal(len(m.GATES[1])))
def apply(psi,G,where,N):
    k=len(where); x=np.moveaxis(psi,where,range(k)); s=x.shape; x=(G@x.reshape(2**k,-1)).reshape(s); return np.moveaxis(x,range(k),where)
def ss(psi,i,j): return .5*float(np.vdot(psi,np.swapaxes(psi,i,j)))-.25*float(np.vdot(psi,psi))
Q,G=gates(); WL={0:.2,4:.8}; WU={2:.6,6:.4}; L={J:multiplet(12,J,rng) for J in WL}; H={J:multiplet(12,J,rng) for J in WU}
if part=='v':
    i0,nn=int(sys.argv[4]),int(sys.argv[5]); sites=[(x,y) for x in range(1,7) for y in (6,7)]+[(x,y) for x in range(1,7) for y in (8,9)]; at={s:i for i,s in enumerate(sites)}
    inside=[(p,q,w) for p,q,w in bonds(range(-2,10),range(4,12)) if all(z[0] in (2,3) and 6<=z[1]<=9 for z in (p,q))]; side=[(p,q,w) for p,q,w in bonds(range(-2,10),range(4,12)) if all(6<=z[1]<=9 for z in (p,q)) and {p[0],q[0]}=={3,4}]
    jobs=[(JL,ML,JU,MU) for JL in WL for ML in L[JL] for JU in WU for MU in H[JU]]; jobs=[z for z in jobs if (z[1],z[3])>=(-z[1],-z[3])][i0::nn]; tot=np.zeros(2)
    for JL,ML,JU,MU in jobs:
        psi=np.multiply.outer(L[JL][ML],H[JU][MU]).reshape([2]*24)
        for X in (0,1,2): psi=apply(psi,Q,[at[s] for s in q_sites(X,8)],24)
        for X in (1,2): psi=apply(psi,G,[at[s] for s in g_sites(X,8)],24)
        w0=WL[JL]/(JL+1)*WU[JU]/(JU+1)*(2 if (ML,MU)!=(0,0) else 1); e=[sum((g if w=='g' else 1.)*ss(psi,at[p],at[q]) for p,q,w in l) for l in (inside,side)]; tot+=w0*np.array(e)
    say(len(jobs),'vectors,',len(inside),'bonds inside,',len(side),'between'); save(f'seams_{seed}_{kind}_v{i0}',list(tot))
else:
    mix=lambda W,V: sum(W[J]/(J+1)*sum(np.outer(v,v) for v in V[J].values()) for J in W); s=m.Seams(Q,G,(legs(mix(WL,L)),1e-9),(legs(mix(WU,H)),1e-9)); a,da=s.small(g,{},{}); b,db=s.side(g,lambda *z:0); say('program: inside %.14f between %.14f'%(a,b)); save(f'seams_{seed}_{kind}_p',[a,b,da,db])
