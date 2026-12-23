# the official verifier's own state gates, Ewald sum and kinetic energy on a few sampled configurations: python3 vp.py CELL STATE_DIR COEF RUN_DIR
import sys, importlib.util, glob, numpy as np, jax, jax.numpy as jnp, types
sys.path.insert(0,'/home/claude/ver'); jax.config.update('jax_enable_x64',True); import eg
from qrec_verify import continuum as C
name,sd,cf,rd=sys.argv[1:5]; g=eg.load(name); c,eta=eg.coefs(g,name,cf); nu=g.n//g.ns; nd=g.n-nu
X=np.load(sorted(glob.glob(rd+'/r*.npz'))[-1])['last'][:3]; m=g.measure(X); E,_=g.energy(m,c); Y=m['Y']
sp=importlib.util.spec_from_file_location('s',sd+'/state.py'); M=importlib.util.module_from_spec(sp); sp.loader.exec_module(M); f=M.build(dict(model='HEG2D',lattice='square',params=dict(N_up=nu,N_dn=nd,rs=float(g.rs),twist='Gamma'))); p={k:jnp.asarray(v) for k,v in np.load(sd+'/params.npz').items()}
model=types.SimpleNamespace(apply=lambda v,x:f(v,x)); cell=C.make_cell(2,'square',nu,nd,g.rs); lp=jax.jit(C.logpsi_fn(model,p)); ok=True
for r in C.state_gates(lambda x:np.asarray(lp(jnp.asarray(x))),cell,Y[:2]): print(name,'gate',r['name'],r['value'],r['pass'],flush=True); ok&=bool(r['pass'])
ew=C.Ewald.build(cell.A); el=jax.jit(C.local_energy_parts_fn(model,p,cell,ew,'fdpsi')); D=[]
for i in range(3): e,tl,tg=el(jnp.asarray(Y[i:i+1])); D.append(abs(float(np.real(e[0]))*1e6/g.n-E[i])); print(name,'local energy, verifier',float(np.real(e[0]))*1e6/g.n,'ours',E[i],flush=True)
print('RESULT gates',ok,'maxdiff %.3f'%max(D))
