# entry form (state_refit.py) against the C++ kernels, for the packaged or refitted coefficients: python3 parity.py CELL COEF|pack OUT_PARAMS
import sys,importlib.util,numpy as np,jax,jax.numpy as jnp,eg
jax.config.update('jax_enable_x64',True); name,cf,out=sys.argv[1:4]
sp=importlib.util.spec_from_file_location('s','state_refit.py'); M=importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
g=eg.load(name); c,eta=eg.coefs(g,name,cf); X=eg.start(g,4,7); g.hmc(X,10,10,.05,1); v=[g.logpsi(x) for x in X]; nu=g.n//g.ns
eg.export(g,c,eta,out); f=M.build(dict(model='HEG2D',lattice='square',params=dict(N_up=nu,N_dn=g.n-nu,rs=float(g.rs),twist='Gamma')))
s,l=f({k:jnp.asarray(q) for k,q in np.load(out).items()},jnp.asarray([a[1] for a in v])); print(name,cf,'log psi, entry form against the kernels: spread',np.ptp(np.asarray(l)-[a[0] for a in v]),'of',np.ptp(np.asarray(l)),flush=True)
