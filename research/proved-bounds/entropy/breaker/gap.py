"""Why check.py lies about 1e-5 below my value: its allowance e * exp(-l) on the diagonal of Y (e = error of R) is added to MY Y; the result must
reproduce check.py's unrounded number.  usage: python3 gap.py NAME ..."""
import math, sys
import numpy as np
sys.path.insert(0, "/tmp/entropy_breaker_copy")
import check, evaluate as ev
for name in sys.argv[1:]:
    c2 = check.load(f"/tmp/entropy_breaker_copy/certificates/{name}.npz"); lat, H, _ = check.geometry(c2); (P, c), = c2["clusters"]; T = c2["T"][0]
    terms = [(R, x, 1) for (a, b, R, Q), x in zip(c2["overlaps"], c2["X"])] + [(Q, x, -1) for (a, b, R, Q), x in zip(c2["overlaps"], c2["X"])]
    v, e_M, delta = check.cluster_floor(check.Exponent(lat, P, c, T, H[0], terms), c2["L"])
    cert = ev.read(name); cert["Xop"] = [ev.Cached(X, len(R)) for X, (R, _) in zip(cert["X"], cert["overlaps"])]; nA = len(P) - len(c)
    mine, R, top, _ = ev.floor(cert, ev.symmetries(cert), ev.Cached(cert["L"], nA), None, None, True)
    up = (nA + 1) // 2; st, pl = ev.coupled(nA, up), ev.path_list(nA); lam = 0
    for q, x in cert["L"].items():
        l, U = np.linalg.eigh(x); V = np.array([st[p] for p in pl[q]]); r = V @ R @ V.T; n = len(l)
        d = (l[:, None] - l[None]) / 2; d = np.where(np.abs(d) < 1e-7, 1e-7, d)
        Y = (U.T @ r @ U) * (d / np.sinh(d)) * np.exp(-(l[:, None] + l[None]) / 2)
        e = (delta + 2.01 * check.polar(U) * check.fro(r) + 2.1 * check.gam(n + 2) * check.fro(U) * check.fro(r)) * 1.01
        lam = max(lam, float(np.linalg.eigvalsh((Y + Y.T) / 2 + np.diag(e * np.exp(-l)))[-1]))
    print(f"{name}: my value {mine:.10f}; my Y with the allowance of check.py {-T * (math.log(lam) + top + e_M):.10f}; check.py unrounded {-T * v:.10f}", flush=True)
