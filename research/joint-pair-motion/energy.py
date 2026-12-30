"""Energies of cells from a shared file, without training:  python energy.py SHARED.npz OUT.json SAMPLES N@rs ...
FROM=dir: also write a training file per cell there (start for train/newton.py)
CENTRE=0: always take the mean of the sum over pairs from the shared file.  Otherwise it is measured in the cell, and lowered where the factor
1 + the sum over pairs would come too close to a change of sign (`lowest`)"""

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


def factor(cell, E, p, x):
    """1 + the sum over pairs, counted from its assumed mean, in shared units.  A change of that mean by d moves it by -N d and nothing else"""
    off = {**p, **{k: 0 * p[k] for k in PAIRS if k in p}}
    a, b = E.energy(p, x), E.energy(off, x)
    return a[2] * b[2] * np.exp(a[1] - b[1]) / cell.kap


def lowest(rs):
    """the least median of the factor: 1.2 from rs 10 on, 2 at rs 5, where it scatters more.  AIM sets it by hand"""
    return float(os.environ.get("AIM", 1.2 + 0.8 * np.clip(np.log2(10 / rs), 0, 1)))


def mean_for(law, cell, b, f):
    """the mean of the sum over pairs for a cell where the factor is f at the mean b: the shared one, or less if the factor would fall below `lowest`"""
    return min(law.bracket, b + (np.median(f) - lowest(cell.c.rs)) / cell.c.n)


def centred(law, Q, N, rs, seed=1, rounds=5, walkers=512, steps=300):
    """the cell with a mean of its sum over pairs that keeps the factor from changing sign"""
    b, x = law.bracket, None
    for i in range(rounds + 1):
        cell = law.cell(N, rs, b)
        p = cell.params(cell.theta(Q))
        E = Engine(cell.c, p)
        if x is None:
            x, mc = start(cell.c, E, p, seed, 600, walkers)
        else:
            x, _ = E.sample(p, x, mc, steps, 25 * (5 / rs) ** 1.55, 900 + i)
        f = factor(cell, E, p, x)
        print("  %d@%g mean %.4f: factor %.2f, other sign %.3f" % (N, rs, b, np.median(f), (f < 0).mean()), flush=True)
        new = mean_for(law, cell, b, f)
        if i == rounds or abs(new - b) * N < 0.15:
            return cell, b
        b = new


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
    """the law and its numbers; NU=0 drops the size dependence of a file that has it, WIDE=1 adds the terms of Law(wide=True) at zero"""
    z = np.load(f)
    law, Q = Law(z["bracket"]), z["Q"]
    wide = Law(z["bracket"], wide=True)
    if len(Q) == wide.size:
        return wide, Q
    if len(Q) > law.size:
        sizes = Law(z["bracket"], sizes=True)
        if os.environ.get("NU") != "0":
            return sizes, Q
        Q = Q[sizes.phi < 3]
    if os.environ.get("WIDE") == "1":
        return wide, np.r_[Q, np.zeros(wide.size - law.size)]
    return law, Q


if __name__ == "__main__":
    f, out, samples = sys.argv[1], sys.argv[2], int(sys.argv[3])
    law, Q = shared_file(f)
    res = {}
    for a in sys.argv[4:]:
        t0 = time.time()
        N, rs = a.split("@")
        cell, b = centred(law, Q, int(N), float(rs)) if os.environ.get("CENTRE", "1") == "1" else (law.cell(int(N), float(rs)), law.bracket)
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
