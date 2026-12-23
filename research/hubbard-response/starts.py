"""does the state hide weight far from where random starts settle? chains from extreme configurations against random ones"""
import sys,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load('final.npz'); R=fast.Resp(st,(.4,),1); L=96; n=32; g=st.geo; rng=np.random.default_rng(5); c,c0=d['coef'],float(d['c0'])
def doublons(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*6+g.lat.x); s[np.roll(o,rng.integers(L))[:42]]=3; return s
def clump(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*6+g.lat.x); q=np.roll(o,rng.integers(16)*6)[:84]; s[q]=np.where((g.lat.x[q]+g.lat.y[q])%2==0,1,2); return s
def ferro(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*6+g.lat.x); q=np.roll(o,rng.integers(16)*6)[:84]; s[q[:42]]=1; s[q[42:]]=2; return s
def chess(): s=np.zeros(L,np.int8); e=np.flatnonzero((g.lat.x+g.lat.y)%2==0); s[rng.permutation(e)[:42]]=3; return s
for nm,f in dict(random=None,doublon_block=doublons,holes_together=clump,spins_apart=ferro,doublons_on_one_sublattice=chess).items():
    x=np.stack([f() for _ in range(n)]) if f else H.random_conf(g.lat,n,42,42,9); r=H.seeds(n,77); _,_,l0,_=R.run(c,c0,x.copy(),r.copy(),ns=1,thin=0,eloc=False); mx=[]
    for b in (5,20,75): _,_,l,_=R.run(c,c0,x,r,burn=0,ns=b,thin=1,eloc=False); mx.append((l.mean().round(1),l.max().round(1)))
    _,e,l,_=R.run(c,c0,x,r,ns=20,thin=2); m=e.mean(0)/L; print(f"{nm:28s} start log|psi| {l0.mean():.1f}, then (mean, max) {mx}, E {m.mean():.5f}({m.std(ddof=1)/np.sqrt(n):.5f}) worst chain {m.max():.4f} log|psi| {l.mean():.2f}",flush=True)
