# python3 parity.py RS ENTRY_STATE.py P [COEF]   (cell from N07_N and N07_PARAMS)
# 1. the kernels at layer strength P against the entry's own state.py; 2. state_refit.py with exported coefficients against the kernels
import sys, importlib.util, numpy as np, jax, jax.numpy as jnp, eg, os
jax.config.update('jax_enable_x64',True)
def mod(p): sp=importlib.util.spec_from_file_location('s',p); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
rs=float(sys.argv[1]); g=eg.load(rs); g.layer(float(sys.argv[3])); h=g.n//2; inst=dict(model='HEG2D',lattice='square',params=dict(N_up=h,N_dn=h,rs=rs,twist='Gamma')); c=g.coef(); eta=np.array([g.q['eta_par'],g.q['eta_anti']])
X=eg.start(g,4,7); g.hmc(X,10,10,.05 if rs>20 else .03,1); v=[g.logpsi(x) for x in X]; Y=jnp.asarray([a[1] for a in v]); l=np.array([a[0] for a in v])
s0,l0=mod(sys.argv[2]).build(inst)({k:jnp.asarray(q) for k,q in g.q.items()},Y); print('kernels against the entry: log psi differs by a constant to',np.ptp(np.asarray(l0)-l))
if len(sys.argv)>4: z=np.load(sys.argv[4]); c=np.zeros(eg.NF); c[:len(z['c'])]=z['c']; eta=z['eta'] if 'eta' in z else eta; eg.setcoef(g,c,eta); l=np.array([g.logpsi(x)[0] for x in X]); Y=jnp.asarray([g.logpsi(x)[1] for x in X])
eg.export(g,c,eta,'/tmp/parity.npz'); s,l1=mod(os.path.join(eg.H,'state_refit.py')).build(inst)(dict(np.load('/tmp/parity.npz')),Y); print('state_refit.py against the kernels: to',np.ptp(np.asarray(l1)-l), '' if len(sys.argv)>4 else f'signs equal to the entry: {bool(np.all(s==s0))}')
