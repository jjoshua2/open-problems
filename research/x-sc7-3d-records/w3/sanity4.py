import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import continuum as CT
import json
inst = json.load(open("/workspace/hubbard/qmbl/data/HEG3D/sc_7_P_7_0_10.json"))
cell = CT.cell_from_instance(inst); ew = CT.Ewald.build(cell.A)
rng = np.random.default_rng(0); X = rng.uniform(size=(64, 7, 3)) @ cell.A; Xf = X.reshape(64, -1)
sys.path.insert(0, "/workspace/x_sc7_3d/repo/research/x-sc7-3d-records/w"); sys.path.insert(0, "/workspace/x_sc7_3d")
import pol7 as p, heg
C = p.Cell(10.); P = p.init()
L = 10 * C.L
Vv = np.asarray(jax.jit(jax.vmap(ew.energy_fn(7)))(Xf))
Vh = heg.potential(X, L)
Vp = np.asarray(jax.jit(jax.vmap(lambda z: p.potential(C, z.reshape(7,3))))(Xf/10.)) * 7 / 1e6
print("verifier V", Vv[:6]); print("heg.py V", Vh[:6]); print("pol7 V", Vp[:6])
print("max|heg-verifier|", np.abs(Vh - Vv).max())
# kinetic by finite differences of logpsi for pol7
f = lambda z: p.logpsi(C, P, z.reshape(7,3)).real
g = jax.jit(jax.vmap(jax.grad(f))); 
lp = np.asarray(jax.jit(jax.vmap(f))(Xf/10.))
h = 1e-4
lap = np.zeros(64)
for a in range(21):
    e = np.zeros(21); e[a] = h
    lap += (np.asarray(jax.jit(jax.vmap(f))(Xf/10.+e)) - 2*lp + np.asarray(jax.jit(jax.vmap(f))(Xf/10.-e)))/h**2
gg = np.asarray(g(Xf/10.)); 
T = -0.5/100 * (lap + (gg*gg).sum(1))
print("FD kinetic total pol7", T[:6])
# verifier slater logpsi and its kinetic
lpv = CT.logpsi_fn(model, variables)
lv = lambda z: lpv(z[None]).real[0]
gl = jax.jit(jax.vmap(jax.grad(lv)))
lvb = np.asarray(lpv(Xf)).real
lapv = np.zeros(64)
for a in range(21):
    e = np.zeros(21); e[a] = h*10
    lapv += (np.asarray(lpv(Xf+e)).real - 2*lvb + np.asarray(lpv(Xf-e)).real)/(h*10)**2
gv = np.asarray(gl(Xf))
print("FD kinetic total verifier", (-0.5*(lapv + (gv*gv).sum(1)))[:6])
print("grad_xrs pol7 norm", np.abs(gg).sum(1)[:4], "grad_bohr verifier norm", np.abs(gv).sum(1)[:4]*10)
