"""lpcmp.py PR: kernel log|psi| against the entry's own JAX function on the configurations fd.py saved (no Laplacian compile)."""
import sys,os,time;sys.path.insert(0,'/home/claude/q04/k');sys.argv,A=['x'],sys.argv[1:]
exec(open('/home/claude/q04/bench.py').read().split('for P in sys.argv')[0]);os.chdir('/home/claude/q04')
from par import kernel
for a in A:
    d,inst,M,p=load(a);p={u:jnp.asarray(v) for u,v in p.items()};info,_,_,k=kernel(a);x=np.load(f'/tmp/x{a}.npy');x=np.concatenate([x,np.random.default_rng(3).random((2,x.shape[1]))*np.sqrt(26*np.pi)*50]) if a=='15' else x
    t=time.time();lp=np.asarray(jax.jit(CT.logpsi_fn(M,p))(x));sg,la=k.logpsi(x);print(a,'dlog',la-lp.real,'sign',np.sign(np.cos(lp.imag))*sg,'%.0f s'%(time.time()-t),flush=True)
