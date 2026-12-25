"""Newton steps with the measured curvature of the energy (qmbl-heg2d-pair-motion/train/newton.py) for one shared set of numbers and several cells.

    python joint.py START.npz OUT.npz STEPS N@lo-hi ...     continues from OUT.npz if it exists; "avg" is the mean over the second half of the steps
    env NW (walkers per cell), SHARE, CLIP, MEMORY, MU, DAMP, SHIFT (steps that start like stochastic reconfiguration), PERIOD

N@lo-hi: walkers of N electrons whose rs sweeps between lo and hi, there and back in PERIOD steps, with a little jitter; N@rs stays at one density.  Trained at a few
densities only, the numbers fit these and are worse in between than without training, so sweep.
Every cell gives force F, overlaps S and curvature D over its own numbers.  They are pulled back to the shared ones through the linear law of law.py, added with
weights (rs / 30)^1.5 / N, so that energies per electron count and the noise of the cells is alike, and averaged over past steps in the shared numbers.  A step never
changes log|psi| of any cell by more than CLIP (rms)."""

import sys
import time

from energy import *  # noqa: F403
from vmc import bad_, esc

env = lambda k, d: type(d)(os.environ.get(k, d))  # noqa: E731
NW, SHARE, CLIP, MEMORY, MU, DAMP, SHIFT = env("NW", 2048), env("SHARE", 0.3), env("CLIP", 0.15), env("MEMORY", 0.95), env("MU", 0.7), env("DAMP", 1e-3), env("SHIFT", 12)
PERIOD, SOFT, FLOOR, FAST, NST = env("PERIOD", 24), 0.25, 0.2, 0.15, 12


class Place:
    """walkers of one size, at one density at a time"""

    def __init__(s, law, N, lo, hi, Q, i, it, x=None, mc=None, rs=None, mean=None):
        s.law, s.N, s.lo, s.hi, s.i = law, N, lo, hi, i
        s.name, s.rng = "%d@%g-%g" % (N, lo, hi) if hi > lo else "%d@%g" % (N, lo), np.random.default_rng([10 + it, N, i])
        s.mean = law.bracket if mean is None else mean
        s.set(s.density(it) if rs is None else rs, Q)
        s.x, s.mc = (x, mc) if x is not None else start(s.c, s.E, s.p, walkers=NW, steps=400)
        s.aim()
        s.move(40)

    def density(s, it):
        if s.hi == s.lo:
            return s.lo
        t = (it / PERIOD + 0.382 * s.i + 0.25 * s.rng.uniform(-1, 1) * 2 / PERIOD) % 1
        return float(s.lo * (s.hi / s.lo) ** (1 - abs(1 - 2 * t)))

    def set(s, rs, Q):
        """the state at density rs; walkers are stretched with it"""
        old = getattr(s, "rs", rs)
        s.rs, s.cell = rs, s.law.cell(s.N, rs, s.mean)
        s.c = s.cell.c
        s.new(Q)
        s.E = Engine(s.c, s.p)
        s.order = np.concatenate([np.arange(*s.E.where[k]) for k in s.cell.keys])
        s.box, s.cap2, s.unit = s.c.L * rs, 25 * (5 / rs) ** 1.55, (2 * np.pi / s.c.L) ** 2 / (2 * rs**2)
        s.weight = (rs / 30) ** 1.5 / s.N
        if hasattr(s, "x") and rs != old:
            s.x, s.mc, s.guide = s.x * (rs / old), s.mc * (rs / old) ** 1.6, s.guide * (rs / old) ** 2

    def new(s, Q):
        s.Q = Q
        s.v = s.cell.theta(Q)
        s.p = s.cell.params(s.v)

    def aim(s):
        s.guide = 1 / np.median((s.E.run(s.p, s.x, 1)[2] ** 2).sum(1))

    def move(s, n):
        s.x, s.acc = s.E.sample(s.p, s.x, s.mc, n, s.cap2, s.rng.integers(2**62), s.guide)

    def centre(s):
        """the mean of the sum over pairs at this size and density (energy.py: mean_for), so that the factor keeps its sign"""
        for _ in range(4):
            s.factor = factor(s.cell, s.E, s.p, s.x[:512])
            new = mean_for(s.law, s.cell, s.mean, s.factor)
            if abs(new - s.mean) * s.N < 0.15:
                return
            s.mean = new
            s.set(s.rs, s.Q)
            s.move(2 * NST)

    def numbers(s, x):
        o = s.E.run(s.p, x, 2)
        return o[3][:, s.order], 1 / (1 + s.guide * (o[2] ** 2).sum(1))

    def batch(s):
        """newton.py: batch.  Force, overlaps and curvature over the numbers of the large cell"""
        s.move(NST)
        s.centre()
        e = s.E.energy(s.p, s.x)[0]
        O0, w = s.numbers(s.x)
        med = np.median(e)
        ok, top = abs(e - med) < bad_(s.c), 5 * np.mean(np.clip(abs(e - med), 0, 0.3 * esc(s.c)))
        ec = np.where(ok, np.clip(e, med - top, med + top), med + top)
        O = O0 - (w @ O0 / w.sum()).astype(np.float32)
        g = -(w * (ec - w @ ec / w.sum())).astype(np.float32) @ O / w.sum()
        Ow = O * np.sqrt(w / w.sum())[:, None].astype(np.float32)
        S, D, x0 = Ow.T @ Ow, 0, s.x
        for t, part in ((0.01, FAST), (1.0, 1.0)):
            x, _ = s.E.sample(s.p, x0, t * s.mc, 1, s.cap2, s.rng.integers(2**62), s.guide)
            d = x - x0
            d -= s.box * np.round(d / s.box)
            Oz, u = s.numbers(x)
            u = np.sqrt(u * w)
            Oz = (Oz - O0) * np.sqrt(u)[:, None].astype(np.float32)
            D = D + (Oz.T @ Oz) * np.float32(part / (2 * u @ (d * d).mean(1)))
        s.x = x
        m = w * ok / (w * ok).sum()
        s.e0 = m @ e
        s.sd, s.err, s.bad = np.sqrt(m @ (e - s.e0) ** 2), np.sqrt((m**2) @ (e - s.e0) ** 2), (w @ ~ok) / w.sum()
        s.O, s.x0, s.w = O, x0, w
        B = s.cell.B.astype(np.float32)
        down = lambda G: np.asarray(B.T @ (B.T @ G).T)  # noqa: E731
        return s.cell.B.T @ g.astype(float), down(S), down(D)

    def try_(s, q, lr):
        """the change of log|psi| by a step of length lr along q: predicted, found, and whether the walkers stay in line"""
        l = s.E.value(s.cell.params(s.v + lr * q), s.x0) - s.l0
        l -= np.median(l)
        pr, top = lr * np.sqrt(s.w @ s.u**2 / s.w.sum()), 8 * np.median(abs(l))
        act = np.sqrt(s.w @ np.clip(l, -top, top) ** 2 / s.w.sum())
        return pr, act, act < 1.5 * pr and np.percentile(abs(l), 98) < 6 * pr


class Model_:
    """running averages of force, overlaps and curvature over the shared numbers"""

    def __init__(s, law):
        n = law.size
        s.law, s.F, s.W, s.var, s.S, s.D = law, np.zeros(n), 0.0, np.zeros(n), np.zeros((n, n), np.float32), np.zeros((n, n), np.float32)

    def add(s, cells, mu):
        """one batch of every cell"""
        own = s.law.own
        F = 0
        for A in (s.S, s.D):
            A *= np.float32(MEMORY)
        s.var *= MEMORY
        scale = (1 - MEMORY) / sum(c.weight for c in cells)
        for c in cells:
            f, S, D = c.batch()
            a, w = c.cell.phi.astype(np.float32), np.float32(scale * c.weight)
            F = F + c.weight * a * f[own]
            s.var += w * a * a * S.diagonal()[own]
            for A, G in ((s.S, S * np.float32(esc(c.c))), (s.D, D + np.float32(SOFT * c.unit) * S)):
                G = G[own][:, own]
                G *= w * a
                G *= a[:, None]
                A += G
        F = F / sum(c.weight for c in cells)
        s.F = F if mu is None else mu * s.F + (1 - mu) * F
        s.W = MEMORY * s.W + 1 - MEMORY

    def solve(s, shift):
        n = len(s.F)
        d = np.sqrt(s.var / s.W + FLOOR**2)  # numbers whose derivative varies little move less
        M = (s.D + np.float32(shift) * s.S) / np.float32(s.W)
        M /= d.astype(np.float32)[:, None]
        M /= d.astype(np.float32)
        damp = np.float32(DAMP * np.median(np.diag(M)))
        M[np.diag_indices(n)] += damp
        while True:
            try:
                L = sl.cho_factor(M, lower=True, check_finite=False)
                break
            except sl.LinAlgError:  # directions no sample has seen, lost in single precision
                M[np.diag_indices(n)] += damp
                print("   curvature lifted", flush=True)
        q = sl.cho_solve(L, (s.F / d).astype(np.float32)) / d
        return q, float(s.F @ q)


if __name__ == "__main__":
    f0, out, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
    T0 = time.time()
    more = os.path.exists(out)
    z = np.load(out if more else f0)
    law, Q = shared_file(out if more else f0)
    it0, avg, navg = (int(z["it"]), z["avg"], int(z["navg"])) if more else (0, Q, 0)
    if more:
        Q = z["last"]
    cells = []
    for i, a in enumerate(sys.argv[4:]):
        N, r = a.split("@")
        lo, hi = (float(v) for v in (r.split("-") * 2)[:2])
        k = str(i)
        cells.append(Place(law, int(N), lo, hi, Q, i, it0, *((z["x" + k], float(z["mc" + k]), float(z["rs" + k]), float(z["mean" + k])) if "x" + k in z.files else ())))
        print("%s ready at rs %.1f [%.0f s]" % (a, cells[-1].rs, time.time() - T0), flush=True)
    m = Model_(law)
    for i in range(8):
        m.add(cells, None if i == 0 else i / (i + 1))
        for s in cells:
            s.set(s.density(it0 - 7 + i), Q)
    print("first force and curvature [%.0f s]" % (time.time() - T0), flush=True)
    hist = z["hist"].tolist() if more else []
    past, clip, share = [], CLIP, SHARE
    calm = lambda s: s.sd / s.N * (s.rs / 30) ** 1.6 / (1 + (5.7 / s.rs) ** 4 + (s.rs / 62) ** 3)  # noqa: E731  spread of the energy, about the same at every density from rs 4.5 to 55

    def save_(it):
        np.savez(out + ".tmp.npz", Q=avg, last=Q, avg=avg, navg=navg, it=it, bracket=law.bracket, hist=np.array(hist), cells=np.array([s.name for s in cells]), **{n + str(i): getattr(s, n) for i, s in enumerate(cells) for n in ("x", "mc", "rs", "mean")})
        os.replace(out + ".tmp.npz", out)

    for it in range(it0, steps):
        t0 = time.time()
        for s in cells:
            s.set(s.density(it), Q)
        m.add(cells, MU)
        worst = [s for i, s in enumerate(cells) if s.bad > 0.003 or len(past) == 5 and calm(s) > 2 * np.median([q[1][i] for q in past])]
        if len(past) == 5 and worst:
            Q, clip, share = past[0][0], 0.7 * clip, 0.7 * share
            print("%d back by 5 steps (%s), steps now at most %.3f" % (it, " ".join(s.name for s in worst), clip), flush=True)
            for i, s in enumerate(cells):
                s.set(past[0][3][i], Q)
                s.x = past[0][2][i]
            for i in range(5):
                m.add(cells, None if i == 0 else i / (i + 1))
            past = []
            continue
        past = (past + [(Q, [calm(s) for s in cells], [s.x0 for s in cells], [s.rs for s in cells])])[-5:]
        for s in cells:
            s.mc *= np.exp(0.3 * (s.acc - 0.65))
        t1 = time.time()
        q, gain = m.solve(0.5**it if it < SHIFT else 0.0)
        for s in cells:
            s.q = s.cell.step(q)
            s.u, s.l0 = s.O @ s.q.astype(np.float32), s.E.value(s.p, s.x0)
            s.way = np.sqrt(s.w @ s.u**2 / s.w.sum())
        lr = min(share, clip / max(s.way for s in cells))
        for _ in range(8):
            r = [s.try_(s.q, lr) for s in cells]
            if all(a[2] for a in r):
                break
            lr *= 0.5
        Q = Q + lr * q
        m.F = m.F - lr * (m.D @ q.astype(np.float32)) / m.W
        if it >= steps // 2:
            navg += 1
            avg = avg + (Q - avg) / navg
        else:
            avg = Q
        hist.append([v for s in cells for v in (s.rs, s.e0 / s.N * 1e6, s.err / s.N * 1e6)])
        print("%d lr %.3f still %.2f  " % (it, lr, gain * 1e6) + "  ".join("%d@%.1f %.1f(%.1f) calm %.0f way %.2f factor %.2f" % (s.N, *hist[-1][3 * i : 3 * i + 3], calm(s) * 1e6, s.way, np.median(s.factor)) for i, s in enumerate(cells)) + "  [%.0f s: %.0f, %.0f]" % (time.time() - T0, t1 - t0, time.time() - t1), flush=True)
        save_(it + 1)
    save_(steps)
