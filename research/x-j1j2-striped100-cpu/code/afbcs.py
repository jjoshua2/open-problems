"""Striped antiferromagnetic BCS pair state: BdG with hopping, a striped field h*(-1)^x and singlet pairing.
f(up i, down j) from the negative-energy quasiparticles.  Scans h and pairing, measures the host energy.
python afbcs.py J2 [L]"""
import sys, numpy as np, pair, cells
J2 = float(sys.argv[1]); L = int(sys.argv[2]) if len(sys.argv) > 2 else 10
name = "sq-%dx%d-%g" % (L, L, J2)
_, _, b, J = cells.cell(name); N = L * L
def bdg_f(h, dnn, ddiag, t2=0.0, mu=0.0, stripe=True):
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
    # up sees +h*s, down sees -h*s (opposite spin). BdG: [[K + h s - mu, D],[D, -(K - h s - mu)]]
    M = np.block([[K + np.diag(h * s - mu), D], [D, -(K + np.diag(-h * s - mu))]])
    e, U = np.linalg.eigh(M)
    occ = U[:, :N]          # negative energies
    uu, vv = occ[:N], occ[N:]
    # pair function: f = uu vv^{-1}?  Use least squares if vv singular
    f = uu @ np.linalg.pinv(vv)
    return f
c = pair.Cell(N, b, J, np.zeros((N, N)))
best = None
for h in (0.0, 0.3, 0.6, 1.0, 1.5, 2.5):
    for dnn, dd, t2 in ((1.0, 0.0, 0.0), (0.3, 1.0, 0.5), (0.0, 1.0, 1.0), (1.0, 0.5, 0.3)):
        f = bdg_f(h, dnn, dd, t2)
        if not np.all(np.isfinite(f)): print("bad", h, dnn); continue
        c.f = np.ascontiguousarray(f)
        x = c.start(16, 1)
        x, o, a, xs = c.run(x, pair.HOST, 3, 60, 30, 2, 0, mode=0)
        m, se = pair.mean_se(o[..., 0])
        print("h %.2f dnn %.2f dd %.2f t2 %.2f  E/N %.6f(%.6f) var/N %.4f acc %.3f" % (h, dnn, dd, t2, m / N, se / N, o[..., 0].var() / N, a.mean()), flush=True)
