import time

from plane import Plane, examples, np, out


def test(n, tw):
    X = examples(n, tw)
    ref = Plane(n, tw, fast=False)
    s = Plane(n, tw)
    r = np.random.default_rng(754300 + n + tw)
    y = X[:, 0]
    x = np.concatenate(
        [
            X[:, :4].reshape(-1, n, 2),
            s.redraw(y, r)[0],
            y + r.normal(size=y.shape) * 0.23,
            y + [0.43, -0.21],
        ]
    )

    def score(s):
        start = time.perf_counter()
        z = s.ev(x)
        return z, time.perf_counter() - start

    z, a = score(ref)
    v, b = score(s)
    j = np.argmax(abs(z[:, 0] - v[:, 0]))
    diff = dict(
        log=abs(z[:, 0] - v[:, 0]).max(),
        sgn=abs(z[:, 1] - v[:, 1]).max(),
        gradient=abs(z[:, 5:] - v[:, 5:]).max(),
        relative=(abs(z[:, 5:] - v[:, 5:]) / (1 + abs(z[:, 5:]))).max(),
        direct=a,
        fast=b,
        rows=len(x),
        minCancel=z[:, 3].min(),
        worst=j,
    )
    print(n, tw, diff, flush=True)
    assert diff["log"] < 1.0e-7 and diff["sgn"] == 0 and diff["relative"] < 1.0e-6
    pol = Plane(n, tw, spin="polar")
    for state in [ref, pol]:
        y = state.site + r.normal(size=(n, 2)) * 0.29
        v = state.ev(y, 2)[0]
        for i in range(2):
            u = y.copy()
            u[2] += state.L[i]
            z = state.ev(u, 2)[0]
            assert (
                z[1] == v[1] * (-1 if (i == 0 or tw) else 1)
                and abs(z[0] - v[0]) < 1.0e-8
            )
            z = state.ev(y + state.unit[i])[0]
            assert z[1] == v[1] and abs(z[0] - v[0]) < 1.0e-8
        d = r.normal(size=y.shape)

        def fd(h):
            a, b = state.ev(np.stack([y + d * h, y - d * h]))
            return (a[0] - b[0]) / (2 * h)

        err = abs((4 * fd(2.0e-5) - fd(4.0e-5)) / 3 - d.ravel() @ v[5:])
        assert err < 1.0e-6
        diff[state.spin + "FD"] = err
    return diff


if __name__ == "__main__":
    out(
        "planeChecks",
        {f"{n}_1{t}": test(n, t) for n, t in [(64, 0), (128, 0), (128, 1)]},
    )
