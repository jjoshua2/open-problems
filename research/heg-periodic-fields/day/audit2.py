"""Check cyclic wraps and derivative traces on actual 128 chains, and score tails."""

from plane import Plane, bank, np, out
from run import meanerr
from sample2 import bounded


def inspect(tag, n, tw):
    x, y = bank(tag)
    s = Plane(n, tw)
    u = x.reshape(-1, n, 2)
    v = []
    for i in range(0, len(u), 64):
        a = u[i : i + 64]
        z = s.ev(a, 1)
        t = s.kinetic(z)
        bal = t - s.K * (z[:, 5:] ** 2).sum(1)
        bounded_bal, bad = bounded(s, a, z)
        assert not bad.any()
        v.append(np.c_[bal, bounded_bal])
    r, b = np.concatenate(v).reshape(*x.shape[:2], 2).transpose(2, 0, 1)
    assert abs(r - y[:, :, 5]).max() < 1.0e-7
    flat = r.ravel()
    checks = []
    for j in [0, abs(flat).argmax()]:
        a = u[j]
        val = s.ev(a, 2)[0]

        def fd(h):
            dx = np.eye(n * 2).reshape(-1, n, 2) * h
            l = s.ev(a + dx)
            h1 = s.ev(a - dx)
            return np.r_[np.trace(l[:, 5:] - h1[:, 5:]), l[:, 0] - h1[:, 0]] / (2 * h)

        err = abs((4 * fd(1.0e-5) - fd(2.0e-5)) / 3 - np.r_[val[2], val[5:]])
        checks.append(
            dict(index=int(j), lap=err[0], energy=s.K * err[0], grad=err[1:].max())
        )
    d = dict(
        pin=meanerr(r.mean(1)),
        regular=meanerr(b.mean(1)),
        regularTime=meanerr(np.subtract(*np.split(b, 2, 1)).mean(1)),
        rawQuantiles=np.quantile(flat, [0, 0.001, 0.01, 0.5, 0.99, 0.999, 1]),
        tests=checks,
    )
    print(tag, d, flush=True)
    out("audit" + tag, d)
    assert max(t["energy"] for t in checks) < 0.01


if __name__ == "__main__":
    for k, n, j in [
        ("hung10", 128, 0),
        ("hung11", 128, 1),
        ("extended224_11", 128, 1),
        ("Trepeat", 64, 0),
    ]:
        inspect(k, n, j)
