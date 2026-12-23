# compares state_refit.py with the C++ kernels (log psi and sign differences), and with the packaged entries at their own settings
import sys, importlib.util, numpy as np, jax, jax.numpy as jnp, eg, time
jax.config.update('jax_enable_x64',True)
def mod(p): sp=importlib.util.spec_from_file_location('s',p); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
for rs,cf in [(50,None),(5,None)]+[(float(a),b) for a,b in zip(sys.argv[1::2],sys.argv[2::2])]:
    g=eg.load(rs); g.layer(1.5); inst=dict(model='HEG2D',lattice='square',params=dict(N_up=57,N_dn=57,rs=float(rs),twist='Gamma')); c=g.coef(); eta=np.array([g.q['eta_par'],g.q['eta_anti']])
    if cf: z=np.load(cf); c=np.zeros(eg.NF); c[:len(z['c'])]=z['c']; eta=z['eta'] if 'eta' in z else eta; eg.setcoef(g,c,eta)
    X=eg.start(g,4,7); g.hmc(X,10,10,.05 if rs==50 else .03,1); v=[g.logpsi(x) for x in X]; Y=jnp.asarray([a[1] for a in v]); eg.export(g,c,eta,'/tmp/p.npz'); p=dict(np.load('/tmp/p.npz')); f=jax.jit(mod('state_refit.py').build(inst)); t=time.time(); s,l=f(p,Y); t1=time.time(); s,l=f(p,Y+0); l=np.asarray(l); print(rs,cf,'offset spread',np.ptp(l-[a[0] for a in v]),f'{time.time()-t1:.2f} s for 4',flush=True)
    if cf is None: s0,l0=mod(f'/home/claude/w/state{int(rs)}.py').build(inst)({k:jnp.asarray(q) for k,q in np.load(f'/home/claude/w/params{int(rs)}.npz').items()},Y); print('  against the packaged entry: max difference',np.abs(l-np.asarray(l0)-np.mean(l-np.asarray(l0))).max(),'signs equal',bool(np.all(s==s0)))
