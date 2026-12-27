import sys, json, numpy as np
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from qrec_verify import hamiltonians as HH
import hc, pair
inst = json.load(open("/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json"))
sl = HH.spin_lattice(inst)
vb = sorted((tuple(sorted((a, b))), 1.0) for a, b, *_ in sl["nn"]) + sorted((tuple(sorted((a, b))), float(sl.get("J2") or 0.0)) for a, b, *_ in sl["nnn"])
ob = sorted((tuple(sorted(map(int, q))), float(j)) for q, j in zip(hc.BONDS, hc.JJ))
print("bonds equal", vb == ob, len(vb), len(ob), sl.get("J1"), sl.get("J2"))
sysd = HH.build(inst); H = sysd.hamiltonian
c0 = pair.Cell(hc.N, hc.BONDS, hc.JJ, hc.fermi(0.0, False))
x = c0.start(8, 5); x, o, a, xs = c0.run(x, pair.HOST, 3, 30, 2, 4, 0, mode=0)
X = np.ascontiguousarray(xs.reshape(-1, hc.N)[:12]).astype(np.int32)
n = hc.N // 2
def logdet(f, X, marsh):
    out = []
    for xx in X:
        up = np.nonzero(xx > 0)[0]; dn = np.nonzero(xx < 0)[0]
        sgn, la = np.linalg.slogdet(f[up][:, dn])
        if marsh: sgn *= (-1) ** int(up.sum())
        out.append(la + 1j * np.pi * (sgn < 0))
    return np.array(out)
xp, mels = H.get_conn_padded(X.astype(np.float64)); flat = xp.reshape(-1, hc.N)
for marsh_in_f, extra in [(False, False), (True, False), (False, True), (True, True)]:
    f = hc.fermi(0.0, marsh_in_f)
    c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); out, r, e = c.probe(X, pair.HOST)
    lp = logdet(f, X, extra); lpc = logdet(f, flat.astype(int), extra).reshape(xp.shape[:2])
    El = np.sum(mels * np.exp(lpc - lp[:, None]), axis=1).real / 4
    print("marshall in f", marsh_in_f, "extra marshall", extra, "cpp E/site", np.round(out[:, 0] / hc.N, 5), "verifier", np.round(El / hc.N, 5), "maxdiff", np.abs(El - out[:, 0]).max())
