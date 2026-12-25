"""Parameter file of a leaderboard entry from fitted weights, and a comparison of the entry's own code with the engine.

python export.py weights.npz ../../qmbl-heg2d-own-energy/states/<instance>        env NE, RS
"""

import importlib.util
import json
import os
import sys

if __name__ == "__main__":
    WEIGHTS, FOLDER = sys.argv[1:3]

import jax
import jax.numpy as jnp
import numpy as np

import cheap
import fn
import newton as nw
import smooth


def export(weights, folder):
    Pt, Pr, D, T0, x = nw.load(weights)
    phi = {"phi_" + k: v for k, v in Pr.items()}
    np.savez(folder + "/params.npz", D=D, T0=np.array(T0), pot_c=nw.C.vc, pot_0=np.array(nw.C.v0), **Pt, **phi)
    return Pt, Pr, D, T0, x


def compare(folder, Pt, Pr, D, T0, x):
    """largest difference in log psi, up to a constant, and whether all signs agree"""
    jax.config.update("jax_enable_x64", True)
    spec = importlib.util.spec_from_file_location("state", os.path.join(folder, "..", "..", "state.py"))
    state = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    psi = jax.jit(state.build(json.load(open(folder + "/instance.json"))))
    z = np.load(folder + "/params.npz")
    sign, log = psi({k: jnp.asarray(z[k]) for k in z.files}, jnp.asarray(x) * nw.RS)
    o = fn.mover_energy(smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), D[2], [nw.form(D, T0)], x, 0)
    d = np.asarray(log) - o[:, 3]
    s = np.asarray(sign) * o[:, 4]
    return np.abs(d - np.median(d)).max(), bool((s == s[0]).all())


if __name__ == "__main__":
    parts = export(WEIGHTS, FOLDER)
    error, signs = compare(FOLDER, *parts[:-1], parts[-1][:128])
    print(
        f"entry against engine on {min(128, len(parts[-1]))} positions: log psi within {error:.1e}, signs equal: {signs}"
    )
