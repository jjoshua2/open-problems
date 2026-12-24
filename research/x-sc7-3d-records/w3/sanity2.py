import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
import json
inst = json.load(open("/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_10.json"))
cell = CT.cell_from_instance(inst)
print("A", cell.A, "n", cell.n)
ew = CT.Ewald.build(cell.A)
model = CT.slater_model(cell); variables = model.init(jax.random.PRNGKey(0), np.zeros((1, cell.n * cell.dim)))
eloc = jax.jit(CT.local_energy_parts_fn(model, variables, cell, ew))
lpv0 = CT.logpsi_fn(model, variables)
rng = np.random.default_rng(0); X = rng.uniform(size=(64, 7, 3)) @ cell.A; Xf = X.reshape(64, -1)
out = eloc(Xf)
sys.path.insert(0, "/workspace/x_sc7_3d/repo/research/x-sc7-3d-records/w")
import pol7 as p
C = p.Cell(10.); P = p.init()
print("pol7 L", C.L, "k", C.k)
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
E, lp = loc(P, Xf / 10.)
Ev = np.asarray(out[0]).real / 7 * 1e6
Ep = np.asarray(E).real
print("diff total uHa/e", np.abs(Ev - Ep).max(), "corr", np.corrcoef(Ev, Ep)[0,1])
print(np.stack([Ev[:6], Ep[:6]],1))
lv = np.asarray(lpv0(Xf))
print("logpsi verifier", np.asarray(lv).real[:6], "pol7", np.asarray(lp).real[:6])
V = jax.jit(jax.vmap(lambda z: p.potential(C, z.reshape(7,3))))(Xf/10.)
print("pot verifier total", np.asarray(out[2])[:6], "pol7 pot total", np.asarray(V)[:6]*7/1e6)
