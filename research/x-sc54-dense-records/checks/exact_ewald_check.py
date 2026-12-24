import os, sys, json, numpy as np, itertools
sys.path.insert(0, "../dress-3d"); sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import jstate3 as js
from qrec_verify import continuum as CO
import jax, jax.numpy as jnp
from scipy.special import erfc
import os
MM = int(os.environ.get("MM", 60))
for rs in (0.5, 1.0, 2.0):
    C = js.Cell(54, rs, 40); L = C.L
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_{rs:g}.json")); cell = CO.cell_from_instance(inst); ew = CO.Ewald.build(cell.A)
    rng = np.random.default_rng(3); x = rng.random((20, 54, 3)) * L
    Vv = np.asarray(jax.vmap(ew.energy_fn(54))(jnp.asarray(x.reshape(20, -1) * rs)))
    # exact Ewald in rs units: pairs + self-image (Madelung) terms, converted to hartree by /rs
    Vx = []
    for xx in x:
        d = (xx[:, None] - xx[None]).reshape(-1, 3); iu = np.triu_indices(54, 1); d = (xx[:, None] - xx[None])[iu]
        Vx.append((js.ewald(L, d, mmax=MM).sum() + 54 * js.madelung(L, mmax=MM)) / rs)
    Vx = np.array(Vx)
    print(rs, "max |exact Ewald - verifier| total Ha", np.abs(Vx - Vv).max(), " per electron Ha", np.abs(Vx - Vv).max() / 54)
