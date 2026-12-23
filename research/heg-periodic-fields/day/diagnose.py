"""Componentwise pinned score fluxes, direct derivative checks, and blocked errors."""

import sys
import time
import resource
from joint2 import trial, envelope, State
from plane import data, bank, np, out


def batches(x):
    a = x.mean()
    z = x - a
    corr = np.array([(z[:, i:] * z[:, :-i]).mean() for i in range(1, 129)]) / z.var()
    pos = 1.0
    for q in corr.reshape(-1, 2).sum(1):
        if q < 0:
            break
        pos += 2 * q
    block = []
    for t in (32, 64, 128, 256, 512):
        s = x[:, : x.shape[1] // t * t].reshape(-1, t).mean(1)
        block.append([t, s.std(ddof=1) / np.sqrt(len(s))])
    v = x.mean(1)
    return dict(
        mean=a,
        chainSE=v.std(ddof=1) / np.sqrt(len(v)),
        blockSE=block,
        lagSE=x.std() * np.sqrt(pos / x.size),
        tau=pos,
        variance=x.var(),
        chains=v,
    )


def flux(key):
    d = data(key)
    assert d["valid"] and d["spin"] == "polar"
    s = trial(d, d["fit"])
    a = envelope(d, d["fit"])
    X, Y = bank("day/" + key)
    with np.load("work/day/" + key + ".npz") as f:
        b = f["bound"]
    old = [batches(b), batches(Y[:, :, 5])]
    names = [
        "pair",
        "dipole",
        "quadrupole",
        "mixed",
        "density",
        "orbital",
        "total",
        "bounded",
    ]
    # Cumulative unnormalized scalar scores after disabling each outer block.
    parts = []
    start = time.monotonic()
    raw = X.reshape(-1, s.n, 2)
    for j in range(0, len(raw), 512):
        x = raw[j : j + 512]
        z = s.ev(x, 1)
        g = z[:, 5:]

        def score(v):
            return -s.K * (v[:, 2] + 2 * (v[:, 5:] * g).sum(1))

        p = a.p.copy()
        seq = []
        seq.append(score(z))
        seq.append(score(a.ev(x, 1)))
        seq.append(score(State.ev(a, x, 1)))
        for idx in [slice(89, 95), slice(42, 72), slice(19, 39)]:
            a.p[idx] = 0.0
            seq.append(score(State.ev(a, x, 1)))
        a.p[:] = p
        c = np.array(seq[::-1])
        parts.append(np.vstack([c[0], np.diff(c, axis=0), c[-1]]).T)
    v = np.vstack(parts).reshape(len(X), X.shape[1], -1)
    err = abs(v[:, :, -1] - Y[:, :, 5]).max()
    assert err < 1.0e-6, err
    t = np.concatenate([v, b[:, :, None]], axis=2)
    m = t.mean(1)

    # Independent trace by finite differences of all 256 gradient entries.
    def deriv(x):
        z = s.ev(x, 1)[0]
        I = np.eye(x.size).reshape(-1, s.n, 2)

        def fd(h):
            u = s.ev(x + I * h)
            v = s.ev(x - I * h)
            assert (u[:, 1] == v[:, 1]).all()
            return np.r_[u[:, 0] - v[:, 0], (u[:, 5:] - v[:, 5:]).trace()] / (2 * h)

        d = (4 * fd(1.0e-5) - fd(2.0e-5)) / 3
        return dict(score=max(abs(d[:-1] - z[5:])), trace=abs(s.K * (d[-1] - z[2])))

    check = [deriv(raw[i]) for i in (0, np.argmax(abs(b)), np.argmax(abs(Y[:, :, 5])))]
    summary = np.c_[m.mean(0), m.std(0, ddof=1) / np.sqrt(len(m))]
    print(key, summary.round(3).tolist(), old[0]["lagSE"], check, flush=True)
    out(
        "flux_" + key,
        dict(
            source=key,
            fields=names,
            summary=summary,
            chainMeans=m,
            covariance=np.cov(m.T) / len(m),
            sumErr=err,
            fd=check,
            bounded=old[0],
            raw=old[1],
            seconds=time.monotonic() - start,
            peakKiB=resource.getrusage(0).ru_maxrss,
        ),
    )


def combine(keys, tag):
    r = [data("flux_" + k) for k in keys]
    assert len(set(keys)) == len(keys)
    assert len({data(k)["fit"] for k in keys}) == 1
    names = r[0]["fields"]
    a = np.array([data(k)["count"] * data(k)["chainCount"] for k in keys])
    w = a / a.sum()
    estimates = np.array([u["summary"] for u in r])
    mean = w @ estimates[:, :, 0]
    cov = np.einsum("k,kij->ij", w**2, np.array([d["covariance"] for d in r]))
    se = np.sqrt(cov.diagonal())
    v = np.c_[mean, se, mean / se]
    stat = np.linalg.solve(cov[:-2, :-2], mean[:-2]) @ mean[:-2]
    out(
        tag,
        dict(
            keys=keys, samples=a, fields=names, meanSEz=v, covariance=cov, omnibus=stat
        ),
    )
    print(tag, v, stat, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "pool":
        combine(sys.argv[3:], sys.argv[2])
    else:
        for k in sys.argv[1:]:
            flux(k)
