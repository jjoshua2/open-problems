import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
import json
inst = json.load(open("/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_10.json"))
cell = CT.cell_from_instance(inst)
ew = CT.Ewald.build(cell.A)
model = CT.slater_model(cell); variables = model.init(jax.random.PRNGKey(0), np.zeros((1, cell.n * cell.dim)))
eloc = jax.jit(CT.local_energy_parts_fn(model, variables, cell, ew))
lpv0 = CT.logpsi_fn(model, variables)
rng = np.random.default_rng(0); X = rng.uniform(size=(64, 7, 3)) @ cell.A; Xf = X.reshape(64, -1)
out = eloc(Xf)
sys.path.insert(0, "/workspace/x_sc7_3d/repo/research/x-sc7-3d-records/w")
import pol7 as p
C = p.Cell(10.); P = p.init()
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
E, lp = loc(P, Xf / 10.)
Et = np.asarray(out[0]).real; T = np.asarray(out[1]).real; V = np.asarray(out[2])
print("verifier E-T-V", np.abs(Et - T - V).max(), " E-T+V", np.abs(Et+T-V).max(), "E+T-V", np.abs(Et + T - V).max())
Ep = np.asarray(E).real * 7 / 1e6
Vp = np.asarray(V if False else jax.jit(jax.vmap(lambda z: p.potential(C, z.reshape(7,3))))(Xf/10.)) * 7 / 1e6
print("pol7 E total", Ep[:5]); print("pol7 V total", Vp[:5])
print("pol7 kinetic total", (Ep - Vp)[:5], " verifier kinetic total", T[:5])
print("V diff", (Vp - V)[:8], "mean", (Vp-V).mean(), "std", (Vp-V).std())
lv = np.asarray(lpv0(Xf)).real
print("logpsi diff", (np.asarray(lp).real - lv)[:8])
print("verifier mean E/7 Ha", Et.mean()/7, "pol7 mean", Ep.mean()/7)
