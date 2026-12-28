import os, sys, json, numpy as np
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
sys.path.insert(0, os.path.abspath("entry"))
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from qrec_verify import hamiltonians as HH
import cells, pair, second, state

os.environ["POLY"] = "0.85"
state.POLY = 0.85

print("=== Cross-checking C++ libpair.so vs JAX state.py vs verifier-rs26 spin_lattice ===")
for j2, fname, npz in [
    (0.44, "square_100_P_0.44.json", "../runs/refit_044_pbc.npz"),
    (0.46, "square_100_P_0.46.json", "../runs/refit_046_pbc.npz"),
    (0.48, "square_100_P_0.48.json", "../runs/refit_048_pbc.npz"),
    (0.6,  "square_100_P_0.6.json",  "../runs/refit_06_pbc.npz"),
]:
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{fname}"))
    sl = HH.spin_lattice(inst)
    z = np.load(npz)
    name = str(z["name"])
    L, M, b, J = cells.cell(name)
    N = L * M
    c = pair.Cell(N, b, J, z["f"])
    tw = np.array(z["tw"], float)
    tw[6] = 0.0
    K = np.zeros((N, N))
    np.add.at(K, (c.bi, c.bj), c.J)
    K = K + K.T
    apply_fn = state.build({"n_sites": N})
    p = dict(f=jnp.asarray(z["f"]), K=jnp.asarray(K), t=tw[0], m=tw[1], q=tw[2], s=tw[3], w=tw[4], k=tw[7])
    X = np.ascontiguousarray(z["x"][:16].astype(np.int8))
    lp_jax = np.asarray(apply_fn(p, jnp.asarray(X)))
    # Check C++ local energy vs JAX connected-element local energy using verifier-rs26 bonds
    nr = second.near(c, -1)
    T = second.table2(c, nr, X)
    # Compute C++ logpsi directly from T? Instead compare host E_L from C++ vs JAX host E_L via verifier bonds!
    # Verify JAX Psi local energy on 4 configs using verifier-rs26 spin_lattice bonds
    vb = [(int(a), int(d), 1.0) for a, d, *_ in sl["nn"]] + [(int(a), int(d), float(sl["J2"])) for a, d, *_ in sl["nnn"]]
    max_dE = 0.0
    for idx in range(4):
        xi = X[idx]
        l0 = lp_jax[idx]
        # exact connected elements under verifier-rs26 J1-J2 H (S.S units)
        diag = 0.0
        flips = []
        weights = []
        for i, j, w in vb:
            if xi[i] == xi[j]:
                diag += 0.25 * w
            else:
                diag -= 0.25 * w
                xf = xi.copy()
                xf[i], xf[j] = xf[j], xf[i]
                flips.append(xf)
                weights.append(0.5 * w)
        lf = np.asarray(apply_fn(p, jnp.asarray(np.stack(flips))))
        el_jax = np.real(diag + np.sum(np.asarray(weights) * np.exp(lf - l0)))
        # C++ E_L from second.run2? Compute via C++ directly:
        # Compare host E_L (C++ T[idx, -1, 0]) against exact host E_L from det(f) with verifier bonds
        # And compare Psi E_L against C++ measure_poly single-step?
        # Even simpler: check C++ host E_L vs exact det(f) with verifier bonds
        def host_lp(cfg):
            up = np.flatnonzero(cfg > 0); dn = np.flatnonzero(cfg < 0)
            sg, la = np.linalg.slogdet(z["f"][np.ix_(up, dn)])
            odd = int(np.sum(up)) + (1 if sg < 0 else 0)
            return la + 1j * np.pi * (odd % 2)
        hl0 = host_lp(xi)
        hel = np.real(diag + sum(w * np.exp(host_lp(xf) - hl0) for w, xf in zip(weights, flips)))
        dE = abs(hel - float(T[idx, -1, 0]))
        if dE > max_dE: max_dE = dE
    print(f"{name}: verifier_bonds={len(vb)}, JAX_finite={np.isfinite(lp_jax).all()}, max|E_L_host(C++) - E_L_host(rs26)| = {max_dE:.2e}, sample_Psi_E_L/N = {el_jax/N:.6f}")

print("\n=== Pooled direct two-seed summary ===")
def pool(e1, s1, e2, s2):
    w1, w2 = 1/s1**2, 1/s2**2
    e = (w1*e1 + w2*e2)/(w1+w2)
    s = (1/(w1+w2))**0.5
    return e, s

rows = [
    ("J1J2/square_100_P_0.44 (POLY=1.0)",  -0.512730, -0.512709, 0.000079, -0.512785, 0.000037),
    ("J1J2/square_100_P_0.44 (POLY=0.85)", -0.512730, -0.512669, 0.000029, -0.512691, 0.000031),
    ("J1J2/square_100_P_0.46 (POLY=0.85)", -0.507440, -0.507389, 0.000031, -0.507432, 0.000026),
    ("J1J2/square_100_P_0.48 (POLY=0.85)", -0.502310, -0.502311, 0.000020, -0.502284, 0.000026),
    ("J1J2/square_100_P_0.6  (POLY=0.85)", -0.478390, -0.478385, 0.000078, -0.478452, 0.000066),
]
for label, bar, e1, s1, e2, s2 in rows:
    ep, sp = pool(e1, s1, e2, s2)
    diff = (ep - bar) * 1e6
    zsc = (ep - bar) / sp
    print(f"{label:38s}: pooled={ep:.6f}({sp*1e6:.0f}u) vs bar={bar:.6f} -> diff={diff:+.1f} u/site ({zsc:+.2f} SE)")
