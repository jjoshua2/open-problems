"""Audit nested real wave sets, the highest-weight condition and native traces."""

import sys
from gas import Gas
from plane import np, out, data, bank
from validation import ewald
from joint2 import envelope


def test(n, tw, spin, key=None):
    d = data(key) if key else dict(n=n, tw=tw, spin=spin, rs=32, fit=None)
    s = Gas(n, tw, spin, d["fit"], d["rs"])
    rng = np.random.default_rng(n + tw + 12345)
    x = s.start(rng, 4)[1] if not key else bank("day/" + key)[0][1, 0]
    v = s.ev(x, 2)[0]
    # An actual global translation leaves the filled real pairs unchanged.
    test = s.ev(x + [0.41, -0.31], 1)[0]
    assert test[1] == v[1]
    tr = abs(v[0] - test[0])
    m = s.up
    for idx in {0, n - 1}:
        for axis in (0, 1):
            w = x.copy()
            w[idx] += s.L[axis]
            a = s.ev(w)[0]
            assert a[1] == v[1] * (-1 if axis == 0 or tw else 1)
            tr = max(tr, abs(v[0] - a[0]))
    X = x.copy()
    X[[0, 1]] = X[[1, 0]]
    h = s.ev(X)[0]
    assert h[1] == -v[1]
    tr = max(tr, abs(v[0] - h[0]))
    raising = 0.0
    if m < n:
        perms = [np.r_[0:i, i + 1 : m + 1, i, m + 1 : n] for i in range(m + 1)]
        c = s.ev(x[np.array(perms)], 1)
        z = c[:, 1] * (-1.0) ** np.arange(m, -1, -1) * np.exp(c[:, 0] - c[:, 0].max())
        raising = abs(z.sum()) / abs(z).sum()

    def trace(h):
        I = np.eye(x.size).reshape(-1, n, 2)
        a = s.ev(x + h * I)
        b = s.ev(x - h * I)
        assert (a[:, 1] == b[:, 1]).all()
        return np.trace(a[:, 5:] - b[:, 5:]) / (2 * h)

    err = abs((4 * trace(0.00001) - trace(0.00002)) / 3 - v[2]) * s.K
    pot = abs(ewald(s, x) - v[4])
    assert tr < 1.0e-6 and raising < 1.0e-7 and err < 0.005 and pot < 0.00001, (
        tr,
        raising,
        err,
        pot,
    )
    # Disable all displacements. Evaluate the free determinant ratio
    # and kinetic trace independently of the correlation envelope.
    a = envelope(d, d["fit"])
    for trial in (s, a):
        trial.p[73:89] = 0
        trial.p[95:98] = 0
    f = (s.ev(x, 1) - a.ev(x, 1))[0]
    sign = 1.0
    log = 0.0
    for i, j in [(0, s.up), (s.up, n)]:
        if i == j:
            continue
        z = x[i:j] @ s.site[i // 2 : j // 2].T
        u, v = np.linalg.slogdet(
            np.stack((np.cos(z), np.sin(z)), axis=2).reshape(j - i, j - i)
        )
        log += v
        sign *= u
    free = 2 * s.K * (s.site**2).sum()
    full = s.ev(x, 1)[0]
    assert full[1] == sign and abs(f[0] - log) < 1.0e-7
    kinetic = abs(free - s.kinetic(f[None])[0])
    assert kinetic < 1.0e-4, kinetic
    r = dict(
        n=n,
        tw=tw,
        spin=spin,
        S=m - n / 2,
        free=free,
        occupationGap=s.shell,
        freeLog=abs(f[0] - log),
        freeKinetic=kinetic,
        kineticFD=err,
        potential=pot,
        raising=raising,
        translateSwapWrap=tr,
    )
    print(key or spin, n, tw, raising, err, kinetic, flush=True)
    return r


if __name__ == "__main__":
    if sys.argv[1:]:
        for k in sys.argv[1:]:
            d = data(k)
            out("test_" + k, test(d["n"], d["tw"], d["spin"], k))
    else:
        out(
            "gasChecks",
            [
                test(n, t, "gas" + s)
                for s in "PSH"
                for n, t in ((64, 0), (128, 0), (128, 1))
            ],
        )
