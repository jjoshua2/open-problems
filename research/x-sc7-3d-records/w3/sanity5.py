import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
import json
rs = 10.
inst = json.load(open("/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_10.json"))
cell = CT.cell_from_instance(inst); ew = CT.Ewald.build(cell.A)
model = CT.slater_model(cell); variables = model.init(jax.random.PRNGKey(0), np.zeros((1, cell.n * cell.dim)))
eloc = jax.jit(CT.local_energy_parts_fn(model, variables, cell, ew))
rng = np.random.default_rng(0); X = rng.uniform(size=(256, 7, 3)) @ cell.A; Xf = X.reshape(256, -1)
out = eloc(Xf)
sys.path.insert(0, "/workspace/x_sc7_3d/repo/research/x-sc7-3d-records/w")
import pol7 as p
C = p.Cell(rs); P = p.init()
Ev = np.asarray(out[0]).real / 7 * 1e6
C.cusp = 0.0
E0 = np.asarray(jax.jit(jax.vmap(p.make_local(C), (None, 0)))(P, Xf / rs)[0]).real
d=np.abs(E0-Ev); print("bare Slater (cusp off): max |pol7 - verifier| uHa/e =", d.max(), "median", np.median(d), " mean", E0.mean()); print(np.sort(d)[-8:])
C.cusp = rs / 4
E1 = np.asarray(jax.jit(jax.vmap(p.make_local(C), (None, 0)))(P, Xf / rs)[0]).real
print("with built-in cusp term: mean local E uHa/e", E1.mean(), "sd", E1.std())
Vv = np.asarray(jax.jit(jax.vmap(ew.energy_fn(7)))(Xf))
Vp = np.asarray(jax.jit(jax.vmap(lambda z: p.potential(C, z.reshape(7,3))))(Xf/10.)) * 7 / 1e6
print("potential diff uHa/e max", np.abs(Vp-Vv).max()/7*1e6, "median", np.median(np.abs(Vp-Vv))/7*1e6)
print("kinetic diff uHa/e max", np.abs((E0-Vp/7*1e6) - (Ev - Vv/7*1e6)).max())
print('signed potential diff uHa/e mean', ((Vp-Vv)/7*1e6).mean())
