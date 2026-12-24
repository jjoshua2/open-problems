import sys,time,numpy as np,importlib.util as iu
sp=iu.spec_from_file_location("pk",sys.argv[1]+"/host_state.py"); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); lp=pk.build(sys.argv[1]+"/state.npz"); z=np.load(sys.argv[1]+"/state.npz"); L=int(z['L']); g=z['nn']; x=np.load(sys.argv[1]+"/configs.npz")["x"]; nc=min(48,len(x)); x=x[:nc].copy(); rng=np.random.default_rng(0); l=lp(x).real; S=int(sys.argv[2]); a=0; t=time.time()
for k in range(S):
    y=x.copy(); b=rng.integers(L,size=nc); j=g[b,rng.integers(4,size=nc)]; hop=rng.random(nc)<.75; q=np.arange(nc); s=rng.integers(2,size=nc)*L
    for off in (0,L):
        m=~hop|(s==off); u,v=x[q,off+b].copy(),x[q,off+j].copy(); y[q[m],off+b[m]]=v[m]; y[q[m],off+j[m]]=u[m]
    n=lp(y).real; ok=rng.random(nc)<np.exp(2*(n-l)); mv=(y!=x).any(1); a+=(ok&mv).sum(); x[ok]=y[ok]; l[ok]=n[ok]
dt=time.time()-t; print('acc of all',a/S/nc,'wall per proposal ms',dt/S/nc*1e3,'-> 2048 sweeps',dt/S/nc*2048*384,'s'); print('check',abs(lp(x).real-l).max(), abs(pk.build(sys.argv[1]+"/state.npz")(x).real-l).max())
