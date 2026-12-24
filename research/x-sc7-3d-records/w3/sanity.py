import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
import json
rs = float(sys.argv[1]) if len(sys.argv) > 1 else 10.
inst = json.load(open(f"/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_{sys.argv[2] if len(sys.argv)>2 else '10'}.json"))
cell = CT.cell_from_instance(inst); ref = CT.hf_energy(cell)
print("verifier HF ref", ref)
ew = CT.Ewald.build(cell.A)
model = CT.slater_model(cell); variables = model.init(jax.random.PRNGKey(0), np.zeros((1, cell.n * cell.dim)))
eloc = jax.jit(CT.local_energy_parts_fn(model, variables, cell, ew))
lpv = CT.logpsi_fn(model, variables)
rng = np.random.default_rng(0); X = rng.uniform(size=(64, 7, 3)) @ cell.A; Xf = X.reshape(64, -1)
out = eloc(Xf)
print([type(o) for o in (out,)] if not isinstance(out, tuple) else len(out))
print([np.asarray(o)[:3] for o in out])
sys.path.insert(0, "/workspace/x_sc7_3d/repo/research/x-sc7-3d-records/w")
import pol7 as p
C = p.Cell(rs); P = p.init()
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
E, lp = loc(P, Xf / rs)
Ev = np.asarray(out[0])
print("verifier E total[:5]", Ev[:5], " pol7 E uHa/e[:5]", np.asarray(E).real[:5])
