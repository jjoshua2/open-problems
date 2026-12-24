import os, sys, time, numpy as np, jax, jax.numpy as jnp, importlib.util
sys.path.insert(0, '.')
import crys64 as c
from qrec_verify import continuum as cn
spec = importlib.util.spec_from_file_location('ref_state', 'ref_state.py'); rs_mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(rs_mod)
inst = {"model": "HEG3D", "lattice": "bcc", "params": {"N_up": 64, "N_dn": 0, "rs": 125, "twist": "Gamma"}}
C = c.Cell(125.0)
print('A diff', np.abs(C.A - rs_mod.geometry(inst)[3]).max(), 'Lc', C.Lc)
P90 = dict(np.load('ref/qmbl-heg3d-bcc64-64-0-90/params.npz'))
th = c.flatten(P90); P = c.unflatten(th)
ref = rs_mod.build(inst)
rng = np.random.default_rng(1)
X = C.sites[None] + 0.3 * 125 * rng.normal(size=(6, 64, 3)); X = X.reshape(6, 192)
s_ref, l_ref = ref(P90, jnp.asarray(X))
l_ours = np.asarray(c.logpsi_batch(C, P, jnp.asarray(X)))
print('logpsi diff vs PR250 state.py', np.abs(l_ours - np.asarray(l_ref)).max())
ew = cn.Ewald.build(C.cell.A)
class M:
    def apply(self, v, z): return ref(v, z)
vk = jax.jit(cn.local_energy_fn(M(), P90, C.cell, ew, 'hessian'))
ours = jax.jit(jax.vmap(c.make_local(C), (None, 0)))
t=time.time(); Ev = np.asarray(vk(jnp.asarray(X))); print('verifier t', time.time()-t)
t=time.time(); Eo, _ = ours(P, jnp.asarray(X)); Eo = np.asarray(Eo); print('ours t', time.time()-t)
print('E_loc verifier', Ev.real); print('E_loc ours', Eo)
print('max abs diff Ha', np.abs(Ev.real - Eo).max())
