"""1) Exact bond and host local-energy parity vs research-stable 2.6 spin_lattice on J1J2/square_64_P_{0.65,0.7,0.8,0.9,1}.
2) Fast striped BdG scan on all five 8x8 striped rows."""
import os, sys, json, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "entry"), "/workspace/hubbard/verifier-rs26"]

import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from qrec_verify import hamiltonians as HH
import pair, cells, state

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

def bdg_f(L, h, dnn, ddiag, t2=0.0, mu=0.0, stripe=True):
    N = L * L
    ix = lambda x, y: (x % L) * L + y % L
    K = np.zeros((N, N)); D = np.zeros((N, N))
    for x in range(L):
        for y in range(L):
            i = ix(x, y)
            for dx, dy in ((1, 0), (0, 1)):
                j = ix(x + dx, y + dy); K[i, j] += -1; K[j, i] += -1
                D[i, j] += dnn * (1 if dx else -1); D[j, i] += dnn * (1 if dx else -1)
            for dx, dy in ((1, 1), (1, -1)):
                j = ix(x + dx, y + dy); K[i, j] += -t2; K[j, i] += -t2
                D[i, j] += ddiag; D[j, i] += ddiag
    s = np.array([(-1) ** (i // L) for i in range(N)], float) if stripe else np.array([(-1) ** (i // L + i % L) for i in range(N)], float)
    M = np.block([[K + np.diag(h * s - mu), D], [D, -(K + np.diag(-h * s - mu))]])
    e, U = np.linalg.eigh(M)
    occ = U[:, :N]
    f = occ[:N] @ np.linalg.pinv(occ[N:])
    f /= np.abs(f).max()
    return np.ascontiguousarray(f)

def ref_local_energy_ss(fn, p, X, bonds, couplings):
    """Exact S.S local energy from research-stable 2.6 spin_lattice bonds using JAX state.py."""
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
        if flips:
            lpf = np.asarray(fn(p, jnp.asarray(np.stack(flips))))
            off = float(np.sum(np.asarray(fJ) * np.exp(lpf - lp0[k]).real))
        else:
            off = 0.0
        out[k] = diag + off
    return out, lp0

print("=== PART 1: research-stable 2.6 BOND & LOCAL-ENERGY PARITY ===", flush=True)
L = 8; N = 64
fn = state.build({"n_sites": N})
f_test = bdg_f(L, 1.0, 0.3, 1.0, 0.5)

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
    ours_lp = out[:, 0]
    ours_el = out[:, 2]

    p = {k: jnp.asarray(v) for k, v in dict(f=f_test, K=K, t=0., m=0., q=1., s=0., w=0., k=1e9).items()}
    El_ver, lp_ver = ref_local_energy_ss(fn, p, X, vb1 + vb2, [sl["J1"]]*len(vb1) + [sl["J2"]]*len(vb2))
    max_dlp = float(np.max(np.abs(lp_ver.real - ours_lp)))
    max_del = float(np.max(np.abs(El_ver - ours_el)))
    print(f"  {iid:22s} | bonds: J1={len(vb1)} J2={len(vb2)} EXACT | max|dlog|={max_dlp:.3e} | max|dE_loc|={max_del:.3e} | listed={listed:.6f}", flush=True)

print("\n=== PART 2: STRIPED BdG SCAN ===", flush=True)
os.makedirs(os.path.join(here, "ckpts"), exist_ok=True)
for iid, j2, listed in TARGETS:
    t0 = time.time()
    name = f"sq-8x8-{j2:g}"
    _, _, b, J = cells.cell(name)
    c = pair.Cell(N, b, J, np.zeros((N, N)))
    best_e = 1e9; best_cfg = None; best_f = None; best_x = None
    for h in (0.4, 0.8, 1.2, 1.8, 2.5, 3.5):
        for dnn, dd, t2 in ((0.0, 1.0, 0.5), (0.3, 1.0, 0.5), (0.5, 1.0, 0.8), (0.0, 1.0, 1.0), (0.3, 0.5, 0.2), (0.0, 0.5, 1.0)):
            f = bdg_f(L, h, dnn, dd, t2, stripe=True)
            if not np.all(np.isfinite(f)): continue
            c.f = f
            x = c.start(16, 1)
            x, o, a, _ = c.run(x, pair.HOST, 2, 40, 20, 2, 0, mode=0)
            m, se = pair.mean_se(o[..., 0])
            e_site = m / N
            if e_site < best_e:
                best_e = e_site; best_cfg = (h, dnn, dd, t2); best_f = f.copy(); best_x = x.copy()
    c.f = best_f
    x = best_x
    x, o, a, xs = c.run(x, pair.HOST, 3, 60, 60, 3, 0, mode=0)
    eh, seh = pair.mean_se(o[..., 0])
    print(f"  {iid:22s} | best BdG {best_cfg} | host={eh/N:.6f}({seh/N:.6f}) | listed={listed:.6f} | dt={time.time()-t0:.1f}s", flush=True)
    np.savez(os.path.join(here, f"ckpts/init_{j2:g}.npz"), name=name, iid=iid, j2=j2, listed=listed, f=best_f, x=x)
