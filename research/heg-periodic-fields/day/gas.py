"""Matched homogeneous fluid controls with nested occupations and scalar correlations."""

import argparse
import json
import resource
import time
from itertools import product
from pathlib import Path
from plane import State, lib, np, data, out
from run import stats, meanerr
from sample2 import sample, bounded
from densities import Basis


class Gas(State):
    def __init__(self, n, tw, spin, fit=None, rs=32):
        super().__init__(n, "fixed", rs, tw if n == 128 else 0)
        self.up = {"gasP": n, "gasH": 3 * n // 4, "gasS": n // 2}[spin]
        self.domain = self.elastic = None
        self.spin = spin
        self.tw = tw
        self.fit = fit
        self.original = False
        self.grid = self.site.copy()
        if n == 64:
            # Same stable tie ordering as competition.compete.Cell.
            g = np.array(list(product(range(9), range(-8, 9))))
        else:
            g = np.array(list(product(range(16), range(-15, 16))))
        k = (g + np.array([1, tw]) * 0.5) @ (2 * np.pi * np.linalg.inv(self.L.T))
        k = k[np.argsort(np.round((k * k).sum(1), 10), kind="stable")]
        self.site = np.ascontiguousarray(
            np.vstack([k[: self.up // 2], k[: (n - self.up) // 2]])
        )
        self.shell = [
            float(np.linalg.norm(k[t // 2]) - np.linalg.norm(k[t // 2 - 1]))
            if t
            else None
            for t in (self.up, n - self.up)
        ]
        assert self.site.shape == (n // 2, 2)
        if n == 128 and spin != "gasH":
            assert min(x for x in self.shell if x is not None) > 1.0e-7

        # Use the frozen polarized backflow in every sector. For non-saturated
        # trials, inherit the opposite-channel short-range pair function.
        def old(name):
            d = json.loads(Path("competition/data/" + name + "32.json").read_text())
            return np.array(d["history"][-1]["p"])

        p = self.p
        p[:101] = old("FM")
        if self.up < n:
            u = old("PM")
            p[1:10] = u[1:10] - u[10:19]
            p[10:19] = 0
        p[81:89] = p[73:81]
        p[99] = self.up
        p[101] = tw
        p[104] = self.up == n
        if n == 128:
            p[[39, 72, 98]] *= 2
        p[1:19] *= np.sqrt(rs / 32)
        if fit:
            d = data(fit)
            assert d["n"] == n and d["spin"] == spin and d["rs"] == rs
            self.basis = Basis(n, **d["basis"])
            self.w = np.array(d["w"])
            assert d["names"] == self.basis.names
            p[:] = d["params"]
            p[101] = tw
        for i, j in [(24, 29), (32, 39), (47, 52), (55, 62), (65, 72)]:
            assert not p[i:j].any()
        assert self.up == p[99] and p[0] == 0 and p[104] == int(self.up == n)
        np.testing.assert_array_equal(p[73:81], p[81:89])
        self.suffix = ""
        if fit and "ceiling" in d:
            assert (n, d["ceiling"], d["inverseWidth"]) == (n, -7.5*n/128, 256/n)
            self.suffix = "cap"
        lib(self, f"./work/day/gas{self.suffix}{n}.so")

    def ev(self, x, mode=0):
        z = State.ev(self, x, mode)
        if self.fit:
            v = self.basis.ev(x, self.w)
            z[:, 0] += v[:, 0]
            z[:, 2] += v[:, 1]
            z[:, 5:] += v[:, 2:]
        return z

    def start(self, rng, chains):
        # An independent disordered set and a perturbed triangular lattice.
        return np.stack(
            [
                rng.permutation(self.grid)
                + rng.normal(size=self.grid.shape) * (0.28 if j % 2 else 0.69)
                for j in range(chains)
            ]
        )

    def guarded(self, rng, chains):
        # Dispersed starts away from tiny determinants. No draws are retained
        # before the subsequent fixed burn. Never screen on energy.
        count = np.zeros(chains, dtype=int)
        x = np.empty((chains, self.n, 2))
        left = np.arange(chains)
        for _ in range(256):
            scale = np.where(left % 2, 0.235, 0.44)
            z = np.stack([rng.permutation(self.grid) for _ in left])
            z += rng.normal(size=z.shape) * scale[:, None, None]
            count[left] += 1
            u = self.ev(z)
            ok = (abs(u[:, 5:]).max(1) < 13.0) & (u[:, 1] != 0)
            x[left[ok]] = z[ok]
            left = left[~ok]
            if not len(left):
                self.attempts = count
                return x
        raise RuntimeError("No regular start", left)


def measure(a):
    start = time.monotonic()
    s = Gas(a.n, a.tw, a.spin, a.fit, a.rs)
    s.attempts = None
    if not a.legacy:
        s.start = s.guarded
    X, accept, rev = sample(
        s, a.seed, a.chains, a.burn, a.count, a.step, a.leaps, a.jitter
    )
    elapsed = time.monotonic() - start
    print(a.name, "draw", accept, elapsed, flush=True)
    vals = []
    reg = []
    for x in X:
        z = s.ev(x, 2)
        t = s.kinetic(z)
        e = t + z[:, 4]
        r = t - s.K * (z[:, 5:] ** 2).sum(1)
        vals.append(np.c_[np.ones(len(x)), e, t, r, e, r, z[:, 3], np.zeros(len(x))])
        reg.append(bounded(s, x, z)[0])
    y = np.stack(vals)
    v = np.stack(reg)
    assert np.isfinite(y).all()
    time1 = time.monotonic() - start
    result = stats(y, time1, s.m)
    del result["color"], result["hist"], result["rangePerChain"]
    result.update({k: t for k, t in vars(a).items() if k != "chains"})
    moves = (np.diff(y[:, :, 4], axis=1) != 0).sum(1)
    result.update(
        attempts=s.attempts,
        chainCount=a.chains,
        changes=moves,
        valid=bool(moves.min() > 0),
        accept=accept,
        rev=rev,
        p=s.p,
        occupied=s.site,
        up=s.up,
        shell=s.shell,
        seconds=time1,
        draw=elapsed,
        peakKiB=resource.getrusage(0).ru_maxrss,
        bound=meanerr(v.mean(1)),
        boundStarts=meanerr(v[::2].mean(1) - v[1::2].mean(1)),
        boundTime=meanerr(np.subtract(*np.split(v, 2, 1)).mean(1)),
    )
    path = Path("work/day/" + a.name + ".npz")
    with path.with_suffix(".tmp").open("wb") as f:
        np.savez(f, x=X, rows=y, bound=v)
    path.with_suffix(".tmp").replace(path)
    out(a.name, result)
    assert result["valid"], a.name
    print(a.name, result["E"], result["balance"], result["bound"], time1, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("seed", type=int)
    p.add_argument("n", type=int)
    p.add_argument("spin")
    for k, d in dict(tw=0, count=1248, burn=950, chains=16, leaps=6, rs=32).items():
        p.add_argument("--" + k, type=int, default=d)
    p.add_argument("--fit")
    p.add_argument("--jitter", type=float, default=0.0)
    p.add_argument("--legacy", action="store_true")
    p.add_argument("--step", type=float, default=0.096)
    measure(p.parse_args())
