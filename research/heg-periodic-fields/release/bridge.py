"""Two unprojected sampling strata, two signed translation integrals, one common shift law."""

import resource
import time

from run import State, np, product, read, save
from scipy.optimize import brentq
from scipy.special import expit


def endpoints(A, B, x, seed):
    rng = np.random.default_rng(seed)
    n, d = A.n, A.d
    sig = np.sqrt(2 / (n * A.p[0]))
    L = A.cell
    N = len(x)
    t = rng.normal(size=(N, d)) * sig @ np.linalg.inv(L)
    t -= np.rint(t)
    mask = rng.random(N) < 0.03
    t[mask] = rng.random((mask.sum(), d)) - 0.5
    u = t @ L
    rho = sum(
        np.exp(-0.5 * ((u + i @ L) ** 2).sum(1) / sig**2)
        for i in np.array(list(product(range(-3, 4), repeat=d)))
    )
    rho = 0.97 * rho + 0.03 * (np.sqrt(2 * np.pi) * sig) ** d / np.linalg.det(L)
    j = rng.choice([-1, 0, 1], N, p=[0.04, 0.92, 0.04])

    def eval3(s):
        l, c, r = [
            s.ev(x + ((i - j)[:, None] * u / 2)[:, None, :], 1 if i else 0)
            for i in [-1, 0, 1]
        ]
        den = np.logaddexp(
            np.log(0.92) + 2 * c[:, 0],
            np.log(0.04) + np.logaddexp(2 * l[:, 0], 2 * r[:, 0]),
        )
        assert (l[:, 1] * r[:, 1] != 0).all()
        w = l[:, 1] * r[:, 1] * np.exp(l[:, 0] + r[:, 0] - den) / rho
        return np.stack(
            [den, w, 0.5 * (s.kinetic(l) + s.kinetic(r)), l[:, 1], r[:, 1]], 1
        )

    return np.c_[eval3(A), eval3(B)]


def solve(rows):
    # Each stratum always has mass 1/2, also after deleting a chain.
    a, d = [np.concatenate(x) for x in rows]
    w = np.r_[np.full(len(a), 0.5 / len(a)), np.full(len(d), 0.5 / len(d))]
    z = np.r_[a, d]
    lr = z[:, 5] - z[:, 0]
    root = brentq(lambda x: w @ expit(lr - x) - 0.5, lr.min() - 1, lr.max() + 1)
    b = expit(lr - root)
    wa = w * (1 - b) * z[:, 1]
    wb = w * b * z[:, 6]
    u, v = wa @ (z[:, 2] + z[:, -1]) / wa.sum(), wb @ (z[:, 7] + z[:, -1]) / wb.sum()
    return np.array(
        [
            u,
            v,
            u - v,
            4 * w @ (b * (1 - b)),
            wa.sum() ** 2 / (wa @ wa) / len(w),
            wb.sum() ** 2 / (wb @ wb) / len(w),
        ]
    )


def run(candidate="vtest"):
    assert candidate in ("vtest", "repair", "repair2")
    seed = {"vtest": 329300, "repair": 331300, "repair2": 332300}[candidate]
    baseline = "s2" if candidate == "repair2" else "confirm"
    start = time.monotonic()
    A, B = State(), State()
    data = []
    for i, (s, key) in enumerate([(A, baseline), (B, candidate)]):
        d = read("release/data/" + key)
        s.p[:] = d["p"]
        bank = np.load("work/" + key + ".npz")
        x = bank["x"][:, ::3].reshape(-1, 54, 3)
        V = bank["rows"][:, ::3, 1] - bank["rows"][:, ::3, 2]
        data.append((x, V))
    rows = []
    for i, (x, V) in enumerate(data):
        a = endpoints(A, B, x, seed + i)
        rows.append(np.c_[a, V.ravel()].reshape(len(V), -1, 11))
    f = solve(rows)
    cov = 0
    for i, b in enumerate(rows):
        h = [
            solve([np.delete(c, j, 0) if k == i else c for k, c in enumerate(rows)])
            for j in range(len(b))
        ]
        cov += np.cov(np.array(h).T, ddof=0) * (len(b) - 1)
    out = dict(
        seed=seed,
        candidate=candidate,
        baseline=baseline,
        fields="original candidate gain overlap weightESS0 weightESS1",
        result=np.c_[f, np.sqrt(cov.diagonal())],
        seconds=time.monotonic() - start,
        changes=[(b[:, :, 3:5] != b[:, :, 8:10]).sum() for b in rows],
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    print(out)
    save("bridge" if candidate == "vtest" else candidate + "Bridge", out)


if __name__ == "__main__":
    import sys

    run(*sys.argv[1:])
