"""Independent chains for the localized singlet and its fixed-Sz control."""

import argparse
import ctypes as ct
import json
import resource
import time
from itertools import product
from math import comb
from pathlib import Path

import numpy as np


def read(path):
    return json.loads(Path(path + ".json").read_text())


def save(name, data):
    Path("release/data/" + name + ".json").write_text(
        json.dumps(data, allow_nan=False, indent=1, default=lambda x: x.tolist()) + "\n"
    )


def rule(order):
    t, w = np.polynomial.legendre.leggauss(order)
    return np.c_[1 + t, w] * 0.5


class State:
    def __init__(self, n=54, kind="pure", rs=None, tw=0):
        assert n in (54, 64, 128) and kind in ("pure", "fixed", "old")
        self.n = n
        self.m = n // 2
        self.d = d = 3 if n == 54 else 2
        self.rs = rs or (90 if d == 3 else 32)
        self.K = 5e5 / n / self.rs**2
        self.pure = kind == "pure"
        assert tw == 0 or (tw == 1 and n == 128)
        p = np.zeros(105)
        if d == 3:
            self.unit = np.eye(3) * (8 * np.pi / 3) ** (1 / 3)
            self.L = self.unit * 3
            a = np.array(list(product(range(3), repeat=3)))
            self.site = np.r_[a, a + 0.5] @ self.unit
            self.cell = (
                (np.ones((3, 3)) * 0.5 - np.eye(3)) @ self.unit
                if self.pure
                else self.unit
            )
            p[:67] = read("joint/data/fX90")["params"]
            if kind != "old":
                p[:67] = read("winding/data/bcc54")["history"][0]["p"]
        else:
            self.unit = np.array([[1, 0], [0.5, np.sqrt(0.75)]]) * np.sqrt(
                2 * np.pi / np.sqrt(3)
            )
            U = np.array([[12, -8], [-2, 12]]) if n == 128 else np.eye(2) * 8
            self.L = U @ self.unit
            a = np.array(list(product(range(-16, 17), repeat=2)))
            b = a @ np.linalg.inv(U)
            a = a[((b >= -1e-9) & (b < 1 - 1e-9)).all(1)]
            self.site = a[np.argsort(a[:, 0] % 2, kind="stable")] @ self.unit
            self.cell = self.unit.copy()
            if not self.pure:
                self.cell[0] *= 2
            p[:101] = read("competition/data/stripe32")["history"][-1]["p"]
            p[101] = tw
            if n == 128:
                p[[39, 72, 98, 99]] *= 2
            if kind != "old":
                for i, j in [
                    (10, 19),
                    (24, 29),
                    (32, 39),
                    (47, 52),
                    (55, 62),
                    (65, 72),
                ]:
                    p[i:j] = 0
            p[1:19] *= np.sqrt(self.rs / 32)
        assert self.site.shape == (n, d) and np.linalg.det(self.cell) > 0
        p[104] = kind == "old"
        self.p = p
        self.order = (self.m + 2) // 2 if self.pure else 1
        self.q = (
            np.r_[rule(self.order), rule(self.order + 1)]
            if self.pure
            else np.array([[0.0, 1.0]])
        )
        self.fn = ct.CDLL(f"./work/p{n}.so").batch
        I, V = ct.c_int, ct.c_void_p
        self.fn.argtypes = [I, ct.c_double, V, V, I, V, V, V, I]
        self.fn.restype = None
        self.logc = np.log([float(comb(self.m, k)) for k in range(self.m + 1)])

    def ev(self, x, mode=0):
        x = np.ascontiguousarray(x, dtype=float).reshape(-1, self.n * self.d)
        z = np.zeros((len(x), 5 + x.shape[1]))
        self.fn(
            len(x),
            self.rs,
            self.p.ctypes.data,
            self.site.ctypes.data,
            self.order,
            self.q.ctypes.data,
            x.ctypes.data,
            z.ctypes.data,
            mode,
        )
        assert np.isfinite(z[:, 1:]).all()
        return z

    def colors(self, x):
        # A score depends on coordinates alone. Split into two groups of exactly m.
        v = np.cos(
            2 * np.pi * (x @ np.linalg.inv(self.unit)) * (1 if self.d == 3 else 0.5)
        )
        a = v.sum(2) if self.d == 3 else v[:, :, 0]
        rank = np.argsort(-a, axis=1)
        return rank, (rank[:, : self.m] >= self.m).sum(1)

    def redraw(self, x, rng):
        rank, k = self.colors(x)
        b = len(x)
        m = self.m
        new = rng.integers(0, m + 1, b)
        r = rng.random((b, 2, m)).argsort(2)
        u = (r < new[:, None, None]) ^ np.array([True, False])[None, :, None]
        perm = np.take_along_axis(
            rank, (-u.astype(int).reshape(b, -1)).argsort(1), axis=1
        )
        return x[np.arange(b)[:, None], perm], 2 * (self.logc[new] - self.logc[k])

    def draw(self, seed, chains, burn, count, thin, step):
        rng = np.random.default_rng(seed)
        x = (
            self.site
            + rng.normal(size=(chains, self.n, self.d))
            * np.where(np.arange(chains) % 2, 0.09, 0.31)[:, None, None]
        )
        if self.pure:
            x[::2] = self.redraw(x[::2], rng)[0]
        z = self.ev(x)
        saved = []
        acc = np.zeros((3, 2))
        for it in range(-burn, count * thin):
            mode = 1 if self.pure and it % 5 == 0 else 2 if it % 11 == 1 else 0
            if mode == 1:
                if getattr(self, "partial", False) and rng.random() < 0.75:
                    from mix import refresh

                    y, extra = refresh(self, x, rng, self.m // 4)
                else:
                    y, extra = self.redraw(x, rng)
            elif mode == 2:
                y = x.copy()
                a = rng.integers(self.m, size=chains)
                b = rng.integers(self.m, size=chains) + self.m
                u = np.arange(chains)
                y[u, a], y[u, b] = x[u, b], x[u, a]
                extra = 0
            else:
                drift = np.clip(step * z[:, 5:], -2, 2)
                noise = rng.normal(size=drift.shape)
                dx = noise + drift
                y = x + step * dx.reshape(x.shape)
            w = self.ev(y)
            if mode == 0:
                rev = dx + np.clip(step * w[:, 5:], -2, 2)
                extra = 0.5 * ((noise**2 - rev**2).sum(1))
            accept = np.log(rng.random(chains)) < 2 * (w[:, 0] - z[:, 0]) + extra
            x[accept] = y[accept]
            z[accept] = w[accept]
            if it >= 0:
                acc[mode] += [accept.sum(), chains]
                if (it + 1) % thin == 0:
                    saved.append(x.copy())
        return np.stack(saved, axis=1), acc[:, 0] / np.maximum(acc[:, 1], 1)

    def kinetic(self, z):
        return -self.K * (z[:, 2] + (z[:, 5:] ** 2).sum(1))

    def project(self, bank, seed):
        x = bank.reshape(-1, self.n, self.d)
        N = len(x)
        rng = np.random.default_rng(seed)
        sig = np.sqrt(2 / (self.p[0] * self.n))
        L = self.cell
        t = rng.normal(size=(N, self.d)) * sig @ np.linalg.inv(L)
        t -= np.rint(t)
        mask = rng.random(N) < 0.03
        t[mask] = rng.random((mask.sum(), self.d)) - 0.5
        u = t @ L
        rho = sum(
            np.exp(-0.5 * ((u + i @ L) ** 2).sum(1) / sig**2)
            for i in np.array(list(product(range(-3, 4), repeat=self.d)))
        )
        rho = 0.97 * rho + 0.03 * (np.sqrt(2 * np.pi) * sig) ** self.d / np.linalg.det(
            L
        )
        j = rng.choice([-1, 0, 1], N, p=[0.04, 0.92, 0.04])
        z = self.ev(x, 2)
        l, c, r = [
            self.ev(x + ((i - j)[:, None] * u / 2)[:, None, :], 1) for i in [-1, 0, 1]
        ]
        ref = np.stack([l, c, r])[j + 1, np.arange(N)]
        np.testing.assert_allclose(ref[:, :4], z[:, :4], rtol=1.0e-9, atol=1.0e-8)
        den = np.logaddexp(
            np.log(0.92) + 2 * c[:, 0],
            np.log(0.04) + np.logaddexp(2 * l[:, 0], 2 * r[:, 0]),
        )
        w = l[:, 1] * r[:, 1] * np.exp(l[:, 0] + r[:, 0] - den) / rho
        assert (l[:, 1] * r[:, 1] != 0).all()
        T = 0.5 * (self.kinetic(l) + self.kinetic(r))
        cross = self.K * (l[:, 5:] * r[:, 5:]).sum(1)
        pin = self.kinetic(z)
        jf = self.K * (z[:, 5:] ** 2).sum(1)
        return np.stack(
            [
                w,
                T + z[:, 4],
                T,
                T - cross,
                pin + z[:, 4],
                pin - jf,
                z[:, 3],
                self.colors(x)[1],
            ],
            1,
        ).reshape(*bank.shape[:2], -1)


def meanerr(a):
    return np.array([a.mean(), a.std(ddof=1) / np.sqrt(len(a))])


def stats(rows, sec, m):
    w, e, t, bal, pin, pbal, c, k = rows.transpose(2, 0, 1)

    def ratio(a, b):
        x = (a * b).mean(1)
        y = b.mean(1)
        u = x.mean() / y.mean()
        v = (x.sum() - x) / (y.sum() - y)
        return np.array([u, v.std() * np.sqrt(len(v) - 1)])

    E = ratio(e, w)
    inf = w * (e - E[0]) / w.mean()

    def diagnostics(a):
        u = a - a.mean()
        ac = (
            [
                np.mean(u[:, :-i] * u[:, i:]) / np.mean(u * u)
                for i in range(1, min(41, a.shape[1]))
            ]
            if u.std() > 0
            else []
        )
        tau = 1.0
        for i in range(0, len(ac) - 1, 2):
            if ac[i] + ac[i + 1] <= 0:
                break
            tau += 2 * (ac[i] + ac[i + 1])
        return dict(
            lag=ac[:4],
            tau=tau,
            essPerSecond=a.size / tau / sec,
            starts=meanerr(a[::2].mean(1) - a[1::2].mean(1)),
            time=meanerr(np.subtract(*np.split(a, 2, 1)).mean(1)),
        )

    return dict(
        E=E,
        T=ratio(t, w),
        balance=ratio(bal, w),
        pinned=meanerr(pin.mean(1)),
        pinBalance=meanerr(pbal.mean(1)),
        pinVariance=pin.var(),
        influenceVariance=inf.var(),
        energy=diagnostics(inf),
        color=diagnostics(k),
        hist=np.bincount(k.ravel().astype(int), minlength=m + 1),
        rangePerChain=np.ptp(k, axis=1),
        cancel=np.quantile(c, [0, 0.01, 0.5]),
        neg=(w < 0).mean(),
        wTail=np.quantile(abs(w / w.mean()), [0.95, 0.99, 1]),
        weightESS=w.mean() ** 2 / (w * w).mean(),
        chains=ratio_by_chain(w, e),
    )


def ratio_by_chain(w, e):
    return (w * e).sum(1) / w.sum(1)


def gap(E):
    a, s = read("winding/data/bccspin")["stats"]["locked"]["E"]
    b, t = read("winding/data/movefX90")["energy"]
    u, v = E
    f = (a - u) / (a - b)
    J = np.array([[1, 0, -1], [0, -1, 1], [1 - f, f, -1]]) * np.array(
        [[1], [1], [1 / (a - b)]]
    )
    cov = (J * np.square([s, t, v])) @ J.T
    return dict(
        gain_remaining_closed=np.c_[[a - u, u - b, f], np.sqrt(cov.diagonal())], cov=cov
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("kind", choices=["pure", "old", "fixed"])
    for k, v in dict(
        n=54, rs=0, tw=0, seed=311200, chains=16, burn=400, count=128, thin=5
    ).items():
        p.add_argument("--" + k, type=int, default=v)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--params")
    p.add_argument("--step", type=float)
    a = p.parse_args()
    assert a.count % 2 == a.chains % 2 == 0 and a.chains >= 4
    s = State(a.n, a.kind, a.rs, a.tw)
    s.partial = a.partial
    if a.params:
        s.p[:] = read("release/data/" + a.params)["p"]
    assert s.p[101] == a.tw and s.p[104] == int(a.kind == "old")
    if s.d == 2:
        assert s.p[99] == s.m
    if a.kind != "old":
        i = 1 + 2 * (9 if s.d == 2 else 6)
        assert not s.p[(i + 1) // 2 : i].any()
        for lo, hi in [(5, 10), (13, 20), (28, 33), (36, 43), (46, 53)]:
            assert not s.p[i + lo : i + hi].any()
        if s.d == 2:
            np.testing.assert_array_equal(s.p[73:81], s.p[81:89])
    t = time.monotonic()
    x, acc = s.draw(
        a.seed,
        a.chains,
        a.burn,
        a.count,
        a.thin,
        a.step or (0.136 if s.d == 3 else 0.18),
    )
    draw = time.monotonic() - t
    print("sampling", draw, acc, flush=True)
    qseed = a.seed + (1000000 if a.n == 128 or a.partial else 1)
    rows = s.project(x, qseed)
    sec = time.monotonic() - t
    out = stats(rows, sec, s.m)
    out.update(
        shiftSeed=qseed,
        spec=vars(a),
        p=s.p,
        seconds=sec,
        draw=draw,
        accept=acc,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    if a.n == 54 and s.rs == 90:
        out["reference"] = gap(out["E"])
    np.savez("work/" + a.name, x=x, rows=rows)
    save(a.name, out)
    print(a.name, out["E"], out["energy"], sec, flush=True)


if __name__ == "__main__":
    main()
