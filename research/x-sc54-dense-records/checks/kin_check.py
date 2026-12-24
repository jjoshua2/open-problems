import os, sys, json, numpy as np
HERE = os.getcwd(); sys.path.insert(0, "../dress-3d"); sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143"); sys.path.insert(0, HERE)
import jax, jax.numpy as jnp; jax.config.update("jax_enable_x64", True)
import fn3, jstate3 as js, state as S
from qrec_verify import continuum as CO
from qrec_verify.molecule import kinetic_parts_batched
rs = 0.5; inst = json.load(open("/workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_0.5.json")); cell = CO.cell_from_instance(inst)
g = fn3.Gas(54, rs); z = np.load("../dress-3d/data/parent54_3.npz"); P = {k: z[k] for k in fn3.KEYS}
rng = np.random.default_rng(7); x = rng.random((3, 54, 3)) * g.C.L
o = g.ev(P, x); Ke = -g.K * np.asarray(o["lap"]); Ge = g.K * np.asarray(o["g2"])
Cj = js.Cell(54, rs, 10); oj = [js.local(Cj, {k: jnp.asarray(P[k], float) for k in S.KEYS}, jnp.asarray(xx)) for xx in x]
Kj = np.array([-Cj.K * float(q["lap"]) for q in oj]); Gj = np.array([Cj.K * float(q["g2"]) for q in oj])
apply = S.build(inst); params = {k: jnp.asarray(np.asarray(v, float)) for k, v in P.items()}
class M:
    def apply(self, v, xb): return (lambda s, l: l + 1j * np.pi * (s < 0))(*apply(v, xb))
lp = CO.logpsi_fn(M(), params)
for meth in ("fwdlap",):
    kin = kinetic_parts_batched(lp, 162, meth)
    Kv, Gv = [], []
    for xx in x:
        a, b = kin(jnp.asarray(xx.reshape(1, -1) * rs)); Kv.append(float(np.real(a)[0]) / 54); Gv.append(float(np.real(b)[0]) / 54)
    Kv, Gv = np.array(Kv), np.array(Gv)
    print("per electron Ha: engine T_lap", Ke, "engine T_grad", Ge)
    print("jax T_lap", Kj, "jax T_grad", Gj)
    print("verifier T_lap", Kv, "verifier T_grad", Gv)
    print("max |engine-verifier| T_lap", np.abs(Ke-Kv).max(), "T_grad", np.abs(Ge-Gv).max(), " kin sum", np.abs((Ke+Ge)-(Kv+Gv)).max())
    print("max |jax-verifier| T_lap", np.abs(Kj-Kv).max(), "T_grad", np.abs(Gj-Gv).max())
