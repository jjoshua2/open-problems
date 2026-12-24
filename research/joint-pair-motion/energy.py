"""Energies of cells from a shared file, without training:  python energy.py SHARED.npz OUT.json SAMPLES N@rs ...
FROM=dir: also write a training file per cell there (start for train/newton.py)
CENTRE=0: always take the mean of the sum over pairs from the shared file.  Otherwise it is measured in the cell where the shared one is off
AIM=1.2: what the factor 1 + the sum over pairs is set to there"""

import sys
import time

from law import *  # noqa: F403


def start(c, E, p, seed=1, steps=600, walkers=4096):
    """walkers from a jittered grid, moved until they forget it"""
    x, mc, cap2 = start_walkers(c, walkers, seed), 2.2 * (26 / c.n) ** 0.89 * c.rs / 10, 25 * (5 / c.rs) ** 1.55
    for i in range(12):
        x, a = E.sample(p, x, mc, steps // 12, cap2, 77 + i)
        mc *= np.exp(np.clip(1.2 * (a - 0.65), -0.7, 0.4))
    return x, mc


def factor(cell, p, x):
    """1 + the sum over pairs, counted from its assumed mean, in shared units.  1 on average if that mean is right"""
    m = Model(cell.c)
    p = {k: jnp.asarray(v) for k, v in p.items()}
    off = {**p, **{k: 0 * p[k] for k in PAIRS if k in p}}
    (s1, a1), (s2, a2) = jax.jit(jax.vmap(lambda x: (m.logpsi(p, x), m.logpsi(off, x))))(jnp.asarray(x))
    return np.asarray(s1 * s2 * jnp.exp(a1 - a2)) / cell.kap


def centred(law, Q, N, rs, low=0.8, aim=1.2, seed=1, rounds=3, walkers=512, steps=300):
    """the cell with the mean of its own sum over pairs, from a few samples, if the factor is below `low`.  Then it is set to `aim`.
    Cells of the training have 1 to 1.8 and get slightly worse when they are set to 1, so they stay as they are"""
    b, x = law.bracket, None
    for i in range(rounds + 1):
        cell = law.cell(N, rs, b)
        p = cell.params(cell.theta(Q))
        E = Engine(cell.c, p)
        if x is None:
            x, mc = start(cell.c, E, p, seed, 600, walkers)
        else:
            x, _ = E.sample(p, x, mc, steps, 25 * (5 / rs) ** 1.55, 900 + i)
        f = factor(cell, p, x)
        print("  %d@%g mean %.4f: factor %.2f, other sign %.3f" % (N, rs, b, np.median(f), (f < 0).mean()), flush=True)
        if i == rounds or np.median(f) > (low if i == 0 else 1.0) and np.median(f) < (9 if i == 0 else 1.6):
            return cell, b
        b += (np.median(f) - aim) / N


def measure(c, E, p, x, mc, samples, unit=True):
    """energy per electron in uHa from the walkers' own means; energies far out (spurious pockets, zeros) are cut at 12 median deviations"""
    cap2, e = 25 * (5 / c.rs) ** 1.55, []
    for i in range(int(np.ceil(samples / len(x)))):
        x, a = E.sample(p, x, mc, 20, cap2, 5000 + i)
        e.append(E.energy(p, x)[0] / c.n * 1e6)
    e = np.array(e)
    med = np.median(e)
    w = 12 * np.median(abs(e - med))
    m = np.clip(e, med - w, med + w).mean(0)
    return dict(E=m.mean(), se=m.std() / np.sqrt(len(m)), sd=float(np.clip(e, med - w, med + w).std()), out=int((abs(e - med) > w).sum()), n=e.size, plain=e.mean(), plain_se=e.mean(0).std() / np.sqrt(e.shape[1]), acc=a), x


def training_file(f, cell, v, x, mc):
    """what train/newton.py starts from"""
    p = cell.params(v)
    keys = sorted(p)
    np.savez(f, cfg=json.dumps(config(cell.c.n, cell.c.rs)), x=x, it=0, key=np.zeros(2, np.uint32), prev=np.zeros(len(v)), mc=mc, avg=v, keys=np.array(keys), **{"p_" + k: a for k, a in p.items()})


def shared_file(f):
    """the law and its numbers; NU=0 drops the size dependence of a file that has it"""
    z = np.load(f)
    law, Q = Law(z["bracket"]), z["Q"]
    if len(Q) > law.size:
        wide = Law(z["bracket"], sizes=True)
        if os.environ.get("NU") != "0":
            return wide, Q
        Q = Q[wide.phi < 3]
    return law, Q


if __name__ == "__main__":
    f, out, samples = sys.argv[1], sys.argv[2], int(sys.argv[3])
    law, Q = shared_file(f)
    res = {}
    for a in sys.argv[4:]:
        t0 = time.time()
        N, rs = a.split("@")
        cell, b = centred(law, Q, int(N), float(rs), aim=float(os.environ.get("AIM", 1.2))) if os.environ.get("CENTRE", "1") == "1" else (law.cell(int(N), float(rs)), law.bracket)
        v = cell.theta(Q)
        p = cell.params(v)
        E = Engine(cell.c, p)
        x, mc = start(cell.c, E, p)
        r, x = measure(cell.c, E, p, x, mc, samples)
        res[a] = {**r, "bracket": b}
        print("%s E %.1f +- %.1f sd %.0f outside %d of %d (uncut %.1f +- %.1f) acc %.2f mc %.2f [%.0f s]" % (a, r["E"], r["se"], r["sd"], r["out"], r["n"], r["plain"], r["plain_se"], r["acc"], mc, time.time() - t0), flush=True)
        json.dump(res, open(out, "w"), indent=1)
        if os.environ.get("FROM"):
            training_file(os.path.join(os.environ["FROM"], a + ".npz"), cell, v, x, mc)
