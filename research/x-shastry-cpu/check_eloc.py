"""Local energy of the #244 route (pair.cpp, S.S units) against the v1.14.3 ShastrySutherland operator (NetKet, Pauli units).
python check_eloc.py instance.json [state.npz]"""
import sys, json, numpy as np, os
V = "/workspace/x_dense_3d_14_38/verifier1143"; sys.path.insert(0, V)
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "weak-magnets"))
import pair, cells, second
from qrec_verify import hamiltonians as H
inst = json.load(open(sys.argv[1])); sysm = H.build(inst); N = sysm.n_sites; L = int(round(N ** .5))
lat = H.spin_lattice(inst); vb = sorted((min(i, j), max(i, j), lat["J1"]) for i, j, _ in lat["nn"]) + sorted((min(i, j), max(i, j), lat["J2"]) for i, j, _ in lat["nnn"])
Lc, M, b, J = cells.cell(f"ss-{L}x{L}-{inst['params']['J']}"); cb = sorted((min(i, j), max(i, j), float(q)) for (i, j), q in zip(b, J))
print(inst["instance_id"], "bonds verifier", len(vb), "route", len(cb), "identical", np.allclose(np.array(vb), np.array(cb)))
r = np.random.default_rng(3); X = np.array([r.permutation(np.repeat([1, -1], N // 2)) for _ in range(24)], np.int32)
if len(sys.argv) > 2:
    z = np.load(sys.argv[2]); f = z["f"]; tw = z["tw"] if "tw" in z.files else None
else:
    f = r.standard_normal((N, N)); tw = None
c = pair.Cell(N, b, J, f)
o = second.table2(c, second.near(c, -1), X)[:, -1]
Hc = sysm.hamiltonian.to_local_operator() if hasattr(sysm.hamiltonian, "to_local_operator") else sysm.hamiltonian
import netket as nk
def psi_host(x):
    up = np.nonzero(x > 0)[0]; dn = np.nonzero(x < 0)[0]; return np.linalg.det(f[np.ix_(up, dn)]) * (-1) ** up.sum()
P = np.array([psi_host(x) for x in X])
# verifier local energy by explicit connected configurations
def vloc(psi_fn, X):
    out = []
    for x in X:
        xp, mels = Hc.get_conn_padded(x[None].astype(np.int8))
        xp = np.asarray(xp[0]); mels = np.asarray(mels[0])
        vals = np.array([psi_fn(y) for y in xp]); out.append((mels * vals).sum() / psi_fn(x))
    return np.array(out)
ev = vloc(psi_host, X)
print("host: max |4*E_route - E_verifier| =", np.abs(4 * o[:, 0] - ev).max(), " scale", np.abs(ev).max())
if tw is not None:
    nr = second.near(c, -1); T = second.table2(c, nr, X); tw = list(map(float, tw))
    def psi_full(x):
        t = second.table2(c, nr, np.asarray(x, np.int32)[None])[:, -1]
        F = second.F2(t, *tw)[0]; return psi_host(x) * F
    e2, _ = second.energy(c, T, X, tw); ev2 = vloc(psi_full, X)
    print("second-order state: max |4*E_route - E_verifier| =", np.abs(4 * e2 - ev2).max(), " scale", np.abs(ev2).max())
