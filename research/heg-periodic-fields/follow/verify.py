"""Independent Fourier amplitude and short cusp geometry, direct Euler rotations."""

from types import FunctionType

import independent as ref
from common import BCC, bank, np, put


def orbitals(s, x):
    L = s.L[0, 0]
    v = x[:, None] - x
    v -= L * np.rint(v / L)
    t = (v * v).sum(2)
    u = ((s.p[95] + s.p[96] * t) * np.maximum(0, 1 - t / 9) ** 3)[:, :, None] * v
    flow = u.sum(1)
    r = np.sqrt(t)
    r[np.diag_indices(54)] = np.inf
    # Exclude the current edge before summation to avoid 1/r^4 cancellation.
    chi = np.maximum(1 - t / 0.85**2, 0) ** 3 / r**4
    dy = np.zeros_like(flow)
    for i, j in zip(*np.where(np.triu(r < 0.85, 1))):
        mask = (np.arange(54) != i) & (np.arange(54) != j)
        w = 1 / (1 + t[i, j] ** 2 * (chi[i, mask] + chi[j, mask]).sum())
        f = -11.25 * r[i, j] * (1 - t[i, j] / 0.85**2) ** 3 / (1 + 8 * r[i, j]) ** 2 * w
        z = f * (v[i, j] + flow[i] - flow[j])
        dy[i] += z
        dy[j] -= z
    v = (x + flow + dy)[:, None] - s.site
    t = ((v - L * np.rint(v / L)) ** 2).sum(2)
    z = np.clip((1 - 4 * t / L**2) / 0.36, 0, 1)
    return np.exp(-0.5 * s.p[0] * t) * z**3 * (10 - 15 * z + 6 * z * z)


def verify(key, kind, short=False):
    s = BCC(kind, short)
    base = ref.signedlog
    if short:
        base = FunctionType(base.__code__, dict(vars(ref), bcc_orb=orbitals))
    i, a, b, c = s.fields.terms.T
    w = s.w[i]

    def signedlog(s, x):
        sign, z = base(s, x)
        rho = np.r_[np.exp(1j * x @ s.fields.q.T).sum(0), 1.0]
        return sign, z + w @ (rho[a] * rho[b] * rho[c]).real

    test = FunctionType(ref.test.__code__, dict(vars(ref), signedlog=signedlog))
    x = bank(key)[0]
    X = [x[0, 0], x[2, 25] + [0.01, 0.03, -0.015], x[7, -1]]
    if short:
        u = X[-1].copy()
        u[27] = u[0] + np.array([0.47, -0.31, 0.11])
        X = [u]
    out = [test(s, y) for y in X]
    put("verify" + key, out)
    assert (
        max(d["localError"] for d in out) < 0.005
        and max(d["gradient"] for d in out) < 1e-6
    )


if __name__ == "__main__":
    import sys

    verify(sys.argv[1], sys.argv[2], len(sys.argv) > 3)
