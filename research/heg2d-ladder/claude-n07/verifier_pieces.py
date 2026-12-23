# the official verifier's own state gates, Ewald sum and kinetic energy on a few sampled configurations: python3 verifier_pieces.py RS STATE_DIR COEF RUN_DIR
import sys, importlib.util, glob, numpy as np, jax, jax.numpy as jnp, types, time, resource
sys.path.insert(0,__import__('os').environ.get('VERIFIER','verifier'))   # a clone of quantum-many-body-leaderboard/verifier
jax.config.update('jax_enable_x64',True); import eg
from qrec_verify import continuum as C
rs=float(sys.argv[1]); sd=sys.argv[2]; g=eg.load(rs); g.layer(1.5); z=np.load(sys.argv[3]); eg.setcoef(g,z['c'],z['eta'])
X=np.load(sorted(glob.glob(sys.argv[4]+'/b*.npz'))[-1])['last'][:3]; m=g.measure(X); E,_=g.energy(m,z['c']); Y=m['Y']
sp=importlib.util.spec_from_file_location('s',sd+'/state.py'); M=importlib.util.module_from_spec(sp); sp.loader.exec_module(M); inst=dict(model='HEG2D',lattice='square',params=dict(N_up=g.n//2,N_dn=g.n//2,rs=rs,twist='Gamma')); f=M.build(inst); p={k:jnp.asarray(v) for k,v in np.load(sd+'/params.npz').items()}
model=types.SimpleNamespace(apply=lambda v,x:f(v,x)); cell=C.make_cell(2,'square',g.n//2,g.n//2,rs); lp=jax.jit(C.logpsi_fn(model,p))
for r in C.state_gates(lambda x:np.asarray(lp(jnp.asarray(x))),cell,Y[:2]): print(rs,r['name'],r['value'],r['pass'],flush=True)
ew=C.Ewald.build(cell.A); el=jax.jit(C.local_energy_parts_fn(model,p,cell,ew,'fdpsi'))
for i in range(3): e,tl,tg=el(jnp.asarray(Y[i:i+1])); print(rs,'local energy, verifier',float(np.real(e[0]))*1e6/g.n,'ours',E[i],flush=True)
