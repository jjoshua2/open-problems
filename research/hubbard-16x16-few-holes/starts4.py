"""does the state hide weight far from where random starts settle? chains from extreme configurations against random ones"""
import sys,numpy as np,pbf,resplib as Q,hubbf as H
st,d=pbf.load(sys.argv[1]); R=Q.Resp(st); L=st.geo.L; N=st.N[0]; n=16; g=st.geo; rng=np.random.default_rng(5); c,c0=d['coef'],float(d['c0'])
def doublons(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*g.lx+g.lat.x); s[np.roll(o,rng.integers(L))[:N]]=3; return s
def clump(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*g.lx+g.lat.x); q=np.roll(o,rng.integers(g.ly)*g.lx)[:2*N]; s[q]=np.where((g.lat.x[q]+g.lat.y[q])%2==0,1,2); return s
def ferro(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*g.lx+g.lat.x); q=np.roll(o,rng.integers(g.ly)*g.lx)[:2*N]; s[q[:N]]=1; s[q[N:]]=2; return s
def chess(): s=np.zeros(L,np.int8); e=np.flatnonzero((g.lat.x+g.lat.y)%2==0); s[rng.permutation(e)[:N]]=3; return s
def shake(X, n=40):          # random hops: the exact arrangements make the determinant singular
    for c_ in X:
        k = 0
        while k < n: i, t = rng.integers(L), rng.integers(2); j = g.nn[i, rng.integers(4)]; ok = (c_[i] >> t & 1) and not (c_[j] >> t & 1); k += ok; c_[i] ^= ok << t; c_[j] ^= ok << t
    return X
for nm,f in dict(doublon_block=doublons,holes_together=clump,spins_apart=ferro,doublons_on_one_sublattice=chess).items():
    x=shake(np.stack([f() for _ in range(n)])) if f else H.random_conf(g.lat,n,N,N,9); r=H.seeds(n,77); _,_,l0,_=R.run(c,c0,x.copy(),r.copy(),ns=1,thin=0,eloc=False); mx=[]
    for b in (5,20,75): _,_,l,_=R.run(c,c0,x,r,every=4,burn=0,ns=b,thin=1,eloc=False); mx.append((l.mean().round(1),l.max().round(1)))
    _,e,l,_=R.run(c,c0,x,r,every=4,ns=20,thin=2); m=e.mean(0)/L; print(f"{nm:28s} start log|psi| {l0.mean():.1f}, then (mean, max) {mx}, E {m.mean():.5f}({m.std(ddof=1)/np.sqrt(n):.5f}) worst chain {m.max():.4f} log|psi| {l.mean():.2f}",flush=True)
