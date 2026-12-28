"""Exact bond and host local-energy parity vs research-stable 2.6 spin_lattice on J1J2/square_64_P_{0.65,0.7,0.8,0.9,1}."""
import os, sys, json, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "entry"), "/workspace/hubbard/verifier-rs26"]

import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from qrec_verify import hamiltonians as HH
import pair, cells, fit, state

TARGETS = [
    ("J1J2/square_64_P_0.65", 0.65, -0.498312),
    ("J1J2/square_64_P_0.7",  0.70, -0.522091),
    ("J1J2/square_64_P_0.8",  0.80, -0.577310),
    ("J1J2/square_64_P_0.9",  0.90, -0.637518),
    ("J1J2/square_64_P_1",    1.00, -0.700508),
]

with open("/workspace/hubbard/open-problems/targets/v1.json") as f:
    v1 = json.load(f)
v1_by_id = {x["instance_id"]: x for x in (v1 if isinstance(v1, list) else v1["instances"])}

def ref_local_energy_ss(fn, p, X, bonds, couplings):
    lp0 = np.asarray(fn(p, jnp.asarray(X)))
    out = np.zeros(len(X), dtype=np.float64)
    for k, x in enumerate(X):
        diag = 0.0; flips = []; fJ = []
        for (i, j), Jij in zip(bonds, couplings):
            if x[i] == x[j]:
                diag += 0.25 * Jij
            else:
                diag -= 0.25 * Jij
                xf = x.copy(); xf[i], xf[j] = xf[j], xf[i]
                flips.append(xf); fJ.append(0.5 * Jij)
        lpf = np.asarray(fn(p, jnp.asarray(np.stack(flips))))
        out[k] = diag + float(np.sum(np.asarray(fJ) * np.exp(lpf - lp0[k]).real))
    return out, lp0

L = 8; N = 64
fn = state.build({"n_sites": N})
ep = (-1.0) ** (np.arange(N) // L)
f_test = fit.bcs2(L, L, -1, -1, d=1.0, nn=0.1) * (1.0 + 0.25 * (ep[:, None] - ep[None, :]))
f_test = np.ascontiguousarray(f_test / np.abs(f_test).max())

print("=== research-stable 2.6 BOND & LOCAL-ENERGY PARITY (striped asymmetric f) ===", flush=True)
for iid, j2, listed in TARGETS:
    inst = v1_by_id[iid]
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((int(a), int(b)))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((int(a), int(b)))) for a, b, *_ in sl["nnn"])
    name = f"sq-8x8-{j2:g}"
    _, _, b, J = cells.cell(name)
    b_arr = np.array(b)
    ob1 = sorted(tuple(sorted(map(int, q))) for q in b_arr[:2*N])
    ob2 = sorted(tuple(sorted(map(int, q))) for q in b_arr[2*N:])
    assert vb1 == ob1 and vb2 == ob2, f"Bond mismatch on {iid}!"
    assert abs(sl["J1"] - 1.0) < 1e-12 and abs(sl["J2"] - j2) < 1e-12

    K = np.zeros((N, N)); np.add.at(K, (b_arr[:, 0], b_arr[:, 1]), J); K = K + K.T
    c = pair.Cell(N, b, J, f_test)
    x = c.start(8, 7)
    x, o, a, xs = c.run(x, pair.HOST, 3, 20, 4, 2, 0, mode=0)
    X = np.ascontiguousarray(xs.reshape(-1, N)[:16])
    out, _, _ = c.probe(X, pair.HOST)

    p = {k: jnp.asarray(v) for k, v in dict(f=f_test, K=K, t=0., m=0., q=1., s=0., w=0., k=1e9).items()}
    El_ver, lp_ver = ref_local_energy_ss(fn, p, X, vb1 + vb2, [sl["J1"]]*len(vb1) + [sl["J2"]]*len(vb2))
    max_dlp = float(np.max(np.abs(lp_ver.real - out[:, 0])))
    max_del = float(np.max(np.abs(El_ver - out[:, 2])))
    print(f"  {iid:22s} | bonds: J1={len(vb1)} J2={len(vb2)} EXACT | max|dlog|={max_dlp:.3e} | max|dE_loc|={max_del:.3e}", flush=True)
    assert max_dlp < 1e-11 and max_del < 1e-11
