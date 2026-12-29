"""does the state hide weight far from where random starts settle? chains from extreme configurations against random ones"""
import sys,numpy as np,pbf,sym,hubbf as H
st,d=pbf.load(sys.argv[1] if len(sys.argv)>1 else 'final.npz'); R=sym.Resp(st,(.4,),1,weights=[1,2**.5,1]); g=st.geo; L=g.L; N=st.N[0]; n=32; ly=g.ly; lx=g.lx; rng=np.random.default_rng(5); c,c0=d['coef'],float(d['c0'])
def doublons(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*lx+g.lat.x); s[np.roll(o,rng.integers(L))[:N]]=3; return s
def clump(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*lx+g.lat.x); q=np.roll(o,rng.integers(ly)*lx)[:2*N]; s[q]=np.where((g.lat.x[q]+g.lat.y[q])%2==0,1,2); return s
def ferro(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*lx+g.lat.x); q=np.roll(o,rng.integers(ly)*lx)[:2*N]; s[q[:N]]=1; s[q[N:]]=2; return s
def chess(): s=np.zeros(L,np.int8); e=np.flatnonzero((g.lat.x+g.lat.y)%2==0); s[rng.permutation(e)[:N]]=3; return s
for nm,f in dict(random=None,doublon_block=doublons,holes_together=clump,spins_apart=ferro,doublons_on_one_sublattice=chess).items():
    x=np.stack([f() for _ in range(n)]) if f else H.random_conf(g.lat,n,N,N,9); r=H.seeds(n,77); _,_,l0,_,_=R.srun(c,c0,x.copy(),r.copy(),ns=1,thin=0,eloc=False); mx=[]
    for b in (5,20,int(sys.argv[2]) if len(sys.argv)>2 else 75): _,_,l,_,_=R.srun(c,c0,x,r,burn=0,ns=b,thin=1,eloc=False); mx.append((l.mean().round(1),l.max().round(1)))
    _,e,l,_,_=R.srun(c,c0,x,r,ns=20,thin=2); m=e.mean(0)/L; print(f"{nm:28s} start log|psi| {l0.mean():.1f}, then (mean, max) {mx}, E {m.mean():.5f}({m.std(ddof=1)/np.sqrt(n):.5f}) worst chain {m.max():.4f} log|psi| {l.mean():.2f}",flush=True)
