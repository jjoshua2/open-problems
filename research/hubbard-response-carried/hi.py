import sys,numpy as np,pbf,resplib as Q,hubbf as H
st,d=pbf.load(sys.argv[1]); R=Q.Resp(st); L=st.geo.L; N=st.N[0]; n=16; g=st.geo; rng=np.random.default_rng(5); c,c0=d['coef'],float(d['c0'])
def clump(): s=np.zeros(L,np.int8); o=np.argsort(g.lat.y*g.lx+g.lat.x); q=np.roll(o,rng.integers(g.ly)*g.lx)[:2*N]; s[q]=np.where((g.lat.x[q]+g.lat.y[q])%2==0,1,2); return s
x=np.stack([clump() for _ in range(n)]); r=H.seeds(n,77)
for ev in (4,1):
    y=x.copy(); q=r.copy(); print('every',ev)
    for k in range(10):
        _,_,l,_=R.run(c,c0,y,q,every=ev,burn=0,ns=1,thin=1,eloc=False); l=np.asarray(l).reshape(-1)
        _,_,f,_=R.run(c,c0,y.copy(),q.copy(),ns=1,thin=0,eloc=False); f=np.asarray(f).reshape(-1)
        print(k,'tracked max %.1f'%l.max(),'fresh max %.1f mean %.1f'%(f.max(),f.mean()),'max diff %.2g'%np.abs(l-f).max(),flush=True)
