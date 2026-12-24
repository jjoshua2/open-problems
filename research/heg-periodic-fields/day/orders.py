"""Physical q controls, signed observables and smooth endpoint interpolation."""

from itertools import product
import sys
import time
from plane import State, np, bank, data, out
from joint2 import envelope
from phase import report, interpolation


def fields(x, d):
    n = d["n"]
    s = State(n)
    G = 2 * np.pi * np.linalg.inv(s.unit.T)
    B = 2 * np.pi * np.linalg.inv(s.L.T)
    grid = np.array([a for a in product(range(-16, 17), repeat=2) if a > (0, 0)])
    k = grid @ B
    r = np.linalg.norm(k, axis=1)
    star = np.vstack([G, G.sum(0)])
    qs = [
        k[r < r.min() + 1.0e-8],
        G[1:2] / 4,
        star[:1] / 2,
        star,
        (G[:1] / 2 + G[1:2] / 4),
        k[(r >= 1) & (r < 2)],
    ]
    labels = ["minimum", "fixed", "stripe", "Bragg", "offAxis", "band12"]
    if d["fit"] and "pattern" in data(d["fit"]):
        q = data("cell_" + d["fit"] + "1" + str(d["tw"]))["q"]
        qs.append(np.array([q]))
        labels.append("imposed")
    z = np.vstack(qs)
    t = z @ np.linalg.inv(B)
    np.testing.assert_allclose(t, np.rint(t), atol=1.0e-7)
    vals = []
    sizes = np.cumsum([len(q) for q in qs])[:-1]
    u = d.get("up", n if d["spin"] == "polar" else n // 2)
    sign = np.where(np.arange(n) < u, 1.0, -1.0)
    for a in x:
        y = np.exp(1j * (a @ z.T))
        rho = np.stack([y.sum(1), np.einsum("j,ijk->ik", sign, y)], axis=1)
        v = [b.mean(2) for b in np.split(abs(rho) ** 2 / n**2, sizes, axis=2)]
        vals.append(np.hstack(v))
    return np.stack(vals), dict(
        labels=[l + p for l in labels for p in ["Charge", "Sz"]],
        qScaled=[np.linalg.norm(q, axis=1).mean() for q in qs],
        counts=[len(q) for q in qs],
    )


def average(z, w):
    a = (z * w[:, :, None]).sum(1)
    b = w.sum(1)
    return np.vstack([a.sum(0), a.sum(0) - a]) / np.r_[b.sum(), b.sum() - b][:, None]


def stats(t):
    return np.c_[t[0], t[1:].std(0) * np.sqrt(len(t) - 2)]


def measure(key):
    start = time.monotonic()
    d = data(key)
    assert d["valid"]
    source = "paired_" + key if key.startswith("domain") else key
    x, y = bank("day/" + source)
    size = 512 if key.startswith("domainL") else 128
    t = np.linspace(0, x.shape[1], size, endpoint=False, dtype=int)
    v, meta = fields(x[:, t], d)
    w = y[:, t, 0]
    a = stats(average(v, w))
    result = dict(
        **meta,
        values=a,
        key=key,
        source=source,
        samples=w.size,
        ess=w.mean() ** 2 / (w * w).mean(),
        maxRelativeWeight=abs(w / w.mean()).max(),
        minLeaveOneMass=((w.sum() - w.sum(1)) / w.sum()).min(),
        units="S(q)/N using spin signs +/-1, qScaled=q*rs",
        rs=d["rs"],
    )
    if d["spin"] in ("pure", "gasS"):
        r = report("day/" + source, d, samples=size)
        c = r["checks"]
        r["unreliable"] = bool(
            c["essFraction"] < 0.1 or min(c[k] for k in c if k.startswith("min")) <= 0
        )
        result["quadrupole"] = r
        if d["rs"] == 32 and not key.startswith("domain"):
            result["omitStripe"] = report(
                "day/" + source, d, omit_stripe=True, samples=size
            )
    result["seconds"] = time.monotonic() - start
    out("order_" + key, result)
    print(
        key, "fixed, stripe, Bragg", a[2:8, 0].round(5), result["seconds"], flush=True
    )


def smooth(prefix, tw):
    # Use the 31 test samples as a common proposal for all four densities.
    k = prefix + "31t" + tw
    d = data(k)
    assert d["rs"] == 31 and d["valid"]
    x, y = bank("day/" + k)
    t = np.linspace(0, x.shape[1], 256, endpoint=False, dtype=int)
    x = x[:, t]
    w = y[:, t, 0]
    v, meta = fields(x, d)
    origin = data(d["fit"])["parent"]
    ref = envelope(d, d["fit"])

    def delta(r):
        if r == 31:
            return w * 0
        fit = origin if r == 32 else prefix + str(r)
        f = data(fit)
        if r != 32:
            assert f["parent"] == origin
        target = envelope(dict(d, rs=r), fit)
        idx = [0, *range(73, 89), 95, 96, 97, 99, 100, 101, 102, 103, 104]
        np.testing.assert_array_equal(ref.p[idx], target.p[idx])
        return 2 * np.stack([target.ev(a)[:, 0] - ref.ev(a)[:, 0] for a in x])

    ell = [delta(r) for r in (30, 31, 32, 33)]

    def weigh(u):
        b = w * np.exp(u - u.max())
        return average(v, b), [b.mean() ** 2 / (b * b).mean(), abs(b / b.mean()).max()]

    table, tails = zip(*(weigh(u) for u in ell))
    u = (np.sqrt([31.0, 32.0]) - np.sqrt(30.0)) / (np.sqrt(33.0) - np.sqrt(30.0))

    def mix(t):
        return weigh((1 - t) * ell[0] + t * ell[-1])

    ends = (table[0] + table[-1]) / 2
    line = (u.mean() - 0.5) * (table[-1] - table[0])
    interpolated, extra = zip(*(mix(t) for t in u))
    interp = (interpolated[0] + interpolated[1]) / 2
    actual = (table[1] + table[2]) / 2
    nonlin = interp - ends - line
    residual = actual - interp
    np.testing.assert_allclose(actual - ends, line + nonlin + residual, atol=1.0e-13)
    unit = d["n"]
    result = dict(
        **meta,
        source=k,
        samples=w.size,
        logDensitySD=[a.std() for a in ell],
        essAndTail=tails,
        interpolationEssAndTail=extra,
        endpointPrediction=[stats(a * unit) for a in interpolated],
        S=[stats(a * unit) for a in table],
        line=stats(unit * line),
        curvature=stats(unit * nonlin),
        path=stats(unit * residual),
        measured=stats(unit * (actual - ends)),
        archive=interpolation(),
    )
    out("smooth_" + k, result)
    print(
        k,
        "S band",
        result["curvature"][-1],
        result["path"][-1],
        min(z[0] for z in tails),
        flush=True,
    )


if __name__ == "__main__":
    if sys.argv[1] == "smooth":
        for k in sys.argv[2:]:
            for tw in ["10"] if "64" in k else ["10", "11"]:
                smooth(k, tw)
    else:
        for k in sys.argv[1:]:
            measure(k)
