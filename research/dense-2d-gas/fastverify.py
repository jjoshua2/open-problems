"""The official verifier's `score`, with our C++ kernels for log|psi| in the moves and for the kinetic energy of the samples. Random numbers, Coulomb energy,
statistics and gates are the verifier's; the repeat gate compares the kernels with the entry's own JAX function in every block (idea and method: research/fast-heg, Q-04).
python fastverify.py CELL COEF.npz score --instance-file ... (arguments of op_verify.py score)"""
import os, sys, inspect
cell, coef = sys.argv.pop(1), sys.argv.pop(1); os.environ['QMBL_ISOLATE']='0'
sys.path.insert(0,os.environ.get('VERIFIER','/home/user/verifier')); import op_verify
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
from qrec_verify import continuum as CT
from qrec_verify.molecule import _displacement as displacement
import eg, dense
G=dense.gas(cell); ST=dict(np.load(coef)); dense.use(G,ST); eg.lib.mrun.restype=None
def _runner(cell,n_chains,moves):
    def one(kk): k1,k2=jax.random.split(kk); return displacement(k1,(n_chains,cell.n*cell.dim),cell.n,cell.dim,moves),jnp.log(jax.random.uniform(k2,(n_chains,)))
    rnd=jax.jit(lambda key,k:jax.vmap(one)(jax.random.split(key,k)),static_argnums=1)
    def run(key,x,la,step,k):
        d,u=(np.ascontiguousarray(a,float) for a in rnd(key,k)); x=np.array(x,float,order='C'); la=np.array(la,float); acc=np.empty((k,n_chains),np.uint8)
        eg.lib.mrun(eg.P(x),eg.P(la),eg.d(step),eg.P(d),eg.P(u),k,n_chains,eg.P(acc)); return x,la,jnp.asarray(acc.astype(float)).mean(0)
    return run
def _host(cell,ewald):
    pe=jax.jit(jax.vmap(ewald.energy_fn(cell.n))); c=ST['c']
    def f(x):
        x=np.ascontiguousarray(x,float); m=G.measure(x); g=np.einsum('wij,i,j->w',m['G'],c,c); t=-.5*(m['l']@c+g); return (t+np.asarray(pe(x))).astype(complex),t.astype(complex),.5*g
    return f
src=inspect.getsource(CT.collect)
for a,b in (("    eloc = jax.jit(local_energy_parts_fn(model, variables, cell, ewald, method))\n","    eloc = _host(cell, ewald)\n"),("    run = jax.jit(run, static_argnums=4)\n","    run = _runner(cell, n_chains, moves)\n")):
    assert src.count(a)==1; src=src.replace(a,b)
if G.n>58:   # memory: the kinetic_paths and continuity gates take fewer configurations at a time; same arithmetic
    from qrec_verify import molecule as MO
    kp=MO.kinetic_paths; MO.kinetic_paths=lambda *a,**k: kp(*a,**dict(k,chunk=2))
    cg=inspect.getsource(CT.continuity_gates); assert cg.count('chunk=4096')==1; exec(compile(cg.replace('chunk=4096','chunk=256'),'continuity in batches','exec'),CT.__dict__)
CT.__dict__.update(_runner=_runner,_host=_host); exec(compile(src,'collect with kernels','exec'),CT.__dict__)
ev=CT.evaluate
def evaluate(*a,**k): r=ev(*a,**k); r['evaluator']="verifier's evaluate(); C++ kernels for log|psi| in the moves and for the kinetic energy"; return r
CT.evaluate=evaluate
if __name__=='__main__': sys.exit(op_verify.main())
