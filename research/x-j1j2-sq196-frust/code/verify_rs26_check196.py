import os, sys, json, numpy as np
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
sys.path.insert(0, os.path.abspath("."))
from qrec_verify import hamiltonians as HH
import cells, pair, second

print("=== Cross-checking C++ libpair.so vs verifier-rs26 spin_lattice (14x14) ===")
for j2 in [0.44, 0.46, 0.48, 0.6]:
    fname = f"/workspace/hubbard/qmbl/data/J1J2/square_196_P_{j2}.json"
    npz = f"../runs/two_{j2}_bc11.npz"
    inst = json.load(open(fname))
    sl = HH.spin_lattice(inst)
    z = np.load(npz)
    name = str(z["name"])
    L, M, b, J = cells.cell(name)
    N = L * M
    c = pair.Cell(N, b, J, z["f"])
    X = np.ascontiguousarray(z["x"][:8].astype(np.int8))
    nr = second.near(c, -1)
    T = second.table2(c, nr, X)
    vb = [(int(a), int(d), 1.0) for a, d, *_ in sl["nn"]] + [(int(a), int(d), float(sl["J2"])) for a, d, *_ in sl["nnn"]]
    max_dE = 0.0
    for idx in range(4):
        xi = X[idx]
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
        def host_lp(cfg):
            up = np.flatnonzero(cfg > 0); dn = np.flatnonzero(cfg < 0)
            sg, la = np.linalg.slogdet(z["f"][np.ix_(up, dn)])
            odd = int(np.sum(up)) + (1 if sg < 0 else 0)
            return la + 1j * np.pi * (odd % 2)
        hl0 = host_lp(xi)
        hel = np.real(diag + sum(w * np.exp(host_lp(xf) - hl0) for w, xf in zip(weights, flips)))
        dE = abs(hel - float(T[idx, -1, 0]))
        if dE > max_dE: max_dE = dE
    print(f"{name}: verifier_bonds={len(vb)}, max|E_L_host(C++) - E_L_host(rs26)| = {max_dE:.2e}")
