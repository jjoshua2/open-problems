"""Independent density products, real-space translations and directional traces."""

from densities import Basis
from plane import Plane, examples, np, out


def test(n):
    b = Basis(n)
    X = examples(n, 0)[:4, 1]
    rng = np.random.default_rng(720000 + n)
    w = rng.normal(size=len(b.names)) * 0.1
    y = b.ev(X, w)
    z = b.ev(X)
    i, a, c, d = b.term.T
    rho = np.c_[np.exp(1j * X @ b.q.T).sum(1), np.ones(len(X))]
    u = (rho[:, a] * rho[:, c] * rho[:, d]).real @ (b.coef * w[i])
    a0 = X[0]

    def trace(h):
        e = (np.eye(2 * n) * h).reshape(-1, n, 2)
        l = b.ev(a0 + e, w)
        r = b.ev(a0 - e, w)
        return np.r_[np.trace(l[:, 2:] - r[:, 2:]), l[:, 0] - r[:, 0]] / (2 * h)

    s = Plane(n)
    zz = X[:, rng.permutation(n)] + rng.integers(-2, 3, X.shape) @ s.L + [0.221, 0.367]
    err = dict(
        reference=abs(u - y[:, 0]).max(),
        weighted=abs(y - np.einsum("i,bij->bj", w, z)).max(),
        wrap=abs(y[:, 0] - b.ev(zz, w)[:, 0]).max(),
        traceGradient=abs((4 * trace(0.0001) - trace(0.0002)) / 3 - y[0, 1:]).max(),
    )
    print(n, err, flush=True)
    assert max(err.values()) < 1e-6
    return dict(error=err, terms=len(b.term), modes=len(b.q), names=len(b.names))


if __name__ == "__main__":
    out("densityChecks", {n: test(n) for n in [64, 128]})
