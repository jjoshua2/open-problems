import os, sys, json, numpy as np
D3 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "dress-3d"); sys.path.insert(0, D3); sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import fn3, jstate3 as js
from qrec_verify import continuum as CO
import jax, jax.numpy as jnp
for rs in (0.5, 1.0, 2.0):
    g = fn3.Gas(54, rs); C = g.C
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_{rs:g}.json")); cell = CO.cell_from_instance(inst); ew = CO.Ewald.build(cell.A)
    rng = np.random.default_rng(3); x = rng.random((40, 54, 3)) * C.L
    Ve = np.asarray(g.ev(js.init(), x)["V"]) * 54 * 1e-6
    Vv = np.asarray(jax.vmap(ew.energy_fn(54))(jnp.asarray(x.reshape(40, -1) * rs)))
    print(rs, "verr(fit, rs units)", C.verr, "max|V_engine-V_verifier| total Ha", np.abs(Ve - Vv).max(), "per e", np.abs(Ve - Vv).max()/54, "V mean", Vv.mean())
