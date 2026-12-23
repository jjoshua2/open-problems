# generalised kernels against the packaged JAX states: python3 parity0.py CELL...
import sys,importlib.util,numpy as np,jax,jax.numpy as jnp,eg
jax.config.update('jax_enable_x64',True)
for name in sys.argv[1:]:
    sp=importlib.util.spec_from_file_location('s',f'/home/claude/w/ent/{name}/state.py'); M=importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
    g=eg.load(name); c,eta=eg.coefs(g,name); X=eg.start(g,4,7); g.hmc(X,10,10,.05,1); v=[g.logpsi(x) for x in X]; nu=g.n//g.ns
    f=M.build(dict(model='HEG2D',lattice='square',params=dict(N_up=nu,N_dn=g.n-nu,rs=float(g.rs),twist='Gamma')))
    s,l=f({k:jnp.asarray(q) for k,q in np.load(f'/home/claude/w/ent/{name}/params.npz').items()},jnp.asarray([a[1] for a in v])); print(name,'log psi against the packaged entry, spread',np.ptp(np.asarray(l)-[a[0] for a in v]),'of',np.ptp(np.asarray(l)),flush=True)
