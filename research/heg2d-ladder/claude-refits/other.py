# energy of another packaged JAX state on our samples, by reweighting: python3 other.py CELL COEF STATE_DIR MAXN OUT PART NPARTS RUN_DIR...
import sys,importlib.util,glob,os,time,types,numpy as np,jax,jax.numpy as jnp
sys.path.insert(0,'/home/claude/ver'); jax.config.update('jax_enable_x64',True); import eg
from qrec_verify import continuum as C
name,cf,sd,N,out,pa,np_=sys.argv[1:8]; N,pa,np_=int(N),int(pa),int(np_); g=eg.load(name); c,eta=eg.coefs(g,name,cf); nu=g.n//g.ns; nd=g.n-nu
X=np.concatenate([np.load(f)['last'] for d in sys.argv[8:] for f in sorted(glob.glob(d+'/r*.npz'))]); X=X[np.random.default_rng(4).permutation(len(X))][:N][pa::np_]
sp=importlib.util.spec_from_file_location('s',sd+'/state.py'); M=importlib.util.module_from_spec(sp); sp.loader.exec_module(M); f=M.build(dict(model='HEG2D',lattice='square',params=dict(N_up=nu,N_dn=nd,rs=float(g.rs),twist='Gamma'))); p={k:jnp.asarray(v) for k,v in np.load(sd+'/params.npz').items()}
model=types.SimpleNamespace(apply=lambda v,x:f(v,x)); cell=C.make_cell(2,'square',nu,nd,g.rs); lp=jax.jit(C.logpsi_fn(model,p)); ew=C.Ewald.build(cell.A); el=jax.jit(C.local_energy_parts_fn(model,p,cell,ew,'fdpsi')); R=[]; t=time.time()
for k,x in enumerate(X):
    m=g.measure(x[None]); E,_=g.energy(m,c); v,y,lj=g.logpsi(x); Y=m['Y']; l=float(np.real(np.asarray(lp(jnp.asarray(Y)))[0])); e=float(np.real(el(jnp.asarray(Y))[0][0]))*1e6/g.n
    R.append((float(E[0]),v,l,e)); 
    if k%16==15 or k==len(X)-1: np.save(f'{out}.{pa}.npy',np.array(R)); print(k+1,'%.0fs'%(time.time()-t),flush=True)
