"""Compare research draws to both unmodified kinetic methods of the isolated packaged state."""
import sys, time, json
from pathlib import Path
import numpy as np
import jax
import jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from qrec_verify import continuum as C, external as EX, molecule as M

d = Path(sys.argv[1]).resolve()
seed = sys.argv[2]
inst = json.loads((d/"instance.json").read_text())
inst["rows"] = []
cell = C.cell_from_instance(inst)
ew = C.Ewald.build(cell.A)
z = np.load(d/(seed+".npz"))
x = z['x']
cols = np.unique(np.linspace(0, x.shape[1]-1, min(32,x.shape[1])).astype(int))
def pick(a):
    return C.spread_pick(a[:,cols],M.KINETIC_PATHS_SAMPLES)
xs = pick(x)
logabs = pick(z['logabs'][..., None])[:,0]
sign = pick(z['sign'][..., None])[:,0]
ts = pick(z['t'][..., None])[:,0]
es = pick(z['e'][..., None])[:,0]
gs = pick(z['g'])
t0 = time.time()
st = EX.load_state("jax:"+str(d/"state.py")+":build", str(d/"params.npz"), inst)
out = {}
try:
    lp = jax.jit(C.logpsi_fn(st.model, st.variables))
    chunk = 4
    def batches(f):
        return [jax.device_get(f(xs[i:i+chunk])) for i in range(0,len(xs),chunk)]
    l = np.concatenate(batches(lp))
    out['logabs_error'] = np.max(np.abs(l.real-logabs))
    out['phase_error'] = np.max(np.abs(np.exp(1j*l.imag)-sign))
    print('log', out, time.time()-t0, flush=True)
    for method in ('revrev', 'fdpsi'):
        fn = jax.jit(C.local_energy_parts_fn(st.model, st.variables, cell, ew, method))
        e,t,g = map(np.concatenate, zip(*batches(fn)))
        out[method] = t
        out[method+'_max_T'] = np.max(np.abs(t-ts))
        out[method+'_max_E'] = np.max(np.abs(e-es))
        out[method+'_max_Tgrad'] = np.max(np.abs(g-.5*(gs*gs).sum(axis=1)))
        print(method,out[method+'_max_T'],out[method+'_max_E'], time.time()-t0, flush=True)
    np.savez(d/(seed+"-cross.npz"),**out)
finally:
    st.close()
