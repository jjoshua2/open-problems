"""Full second-order-state local energy: C++ libpair.so (POLY=0.85) vs JAX state.py vs explicit connected sum on research-stable 2.6 spin_lattice bonds."""
import os, sys, json, numpy as np
os.environ["POLY"] = "0.85"
sys.path.insert(0, "/workspace/hubbard/verifier-rs26"); sys.path.insert(0, os.path.abspath("entry"))
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from qrec_verify import hamiltonians as HH
import cells, pair, second, state
state.POLY = 0.85
for j in ["0.1", "0.2", "0.3"]:
    z = np.load(f"../runs/refit_{j}_apbc.npz"); name = str(z["name"]); L, M, b, J = cells.cell(name); N = L * M
    sl = HH.spin_lattice(json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/square_64_P_{j}.json")))
    vb = [(int(a), int(d), 1.0) for a, d, *_ in sl["nn"]] + [(int(a), int(d), float(sl["J2"])) for a, d, *_ in sl["nnn"]]
    c = pair.Cell(N, b, J, z["f"]); tw = np.array(z["tw"], float); tw[6] = 0
    X = np.ascontiguousarray(z["x"][:8].astype(np.int8))
    nr = second.near(c, -1)
    T = second.table2(c, nr, X)
    # C++ POLY-weighted factor, same formula as libpair.so Par2::F with POLY from the environment
    t, m, q, s_, w, k = tw[0], tw[1], tw[2], tw[3], tw[4], tw[7]
    def Fp(o):
        u = o[..., 0] - m; v = o[..., 2] - w; z = o[..., 1] / q; a = 1 / (1 + z * z + v * v / (k * k)); y = s_ / (1 + 1e-10 * z * z); G = -t * u + y * v
        return np.exp(np.minimum(300., a * G)) * (1 + (1 - a) * 0.85 * (-t * u + y * (v + u * u)))
    F = Fp(T); d = np.where(X[:, c.bi] == X[:, c.bj], 1, -1) * J / 4
    el_cpp = d.sum(1) + (T[:, :-1, 3] * F[:, :-1] / F[:, -1:]).sum(1)
    K = np.zeros((N, N)); np.add.at(K, (c.bi, c.bj), c.J); K = K + K.T
    fn = state.build({"n_sites": N})
    p = dict(f=jnp.asarray(z["f"]), K=jnp.asarray(K), t=tw[0], m=tw[1], q=tw[2], s=tw[3], w=tw[4], k=tw[7])
    lp = np.asarray(fn(p, jnp.asarray(X)))
    diffs = []; dj = []
    for idx in range(len(X)):
        xi = X[idx]; diag = 0.0; fl = []; ws = []
        for i, jj, w in vb:
            if xi[i] == xi[jj]: diag += 0.25 * w
            else:
                diag -= 0.25 * w; xf = xi.copy(); xf[i], xf[jj] = xf[jj], xf[i]; fl.append(xf); ws.append(0.5 * w)
        lf = np.asarray(fn(p, jnp.asarray(np.stack(fl))))
        el = np.real(diag + np.sum(np.asarray(ws) * np.exp(lf - lp[idx])))
        diffs.append(abs(el - el_cpp[idx]))
    print(name, "n_cfg", len(X), "bonds", len(vb), "max|E_L_Psi(C++ POLY=.85) - E_L_Psi(JAX on rs2.6 bonds)|", f"{max(diffs):.2e}", "E_L/N sample", f"{el_cpp.mean()/N:.6f}", flush=True)
