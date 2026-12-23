"""One regularized update per fresh bank, using pinned chain scores only."""

import sys
import time

from run import State, np, read, save


def fit(key, tag, extra=None):
    info = read("release/data/" + key)
    a = info["spec"]
    s = State(a["n"], a["kind"], a["rs"], a["tw"])
    s.p[:] = info["p"]
    bank = np.load("work/" + key + ".npz")
    x = bank["x"][:12, ::3].reshape(-1, s.n, s.d)
    e = bank["rows"][:12, ::3, 4].ravel()
    start = time.monotonic()
    # Include uncontracted orbital and backflow directions. A finite-bank
    # gradient metric for moving nodes is a regularizer, not a population Hessian.
    amp = list(range(1, 7 if s.d == 3 else 10))
    idx = amp + [0, 95, 96]
    if extra:
        assert extra == "virtual" and s.d == 3
        idx.extend([97, 98])

    def feat(i):
        z = s.p[i]
        eps = 2e-5
        s.p[i] = z + eps
        u = s.ev(x)
        s.p[i] = z - eps
        v = s.ev(x)
        s.p[i] = z
        assert (u[:, 1] == v[:, 1]).all()
        return np.c_[u[:, 0] - v[:, 0], u[:, 5:] - v[:, 5:]] / (2 * eps)

    f = np.stack([feat(i) for i in idx], 1)

    def update(f, e, damping):
        v = f[:, :, 0]
        g = f[:, :, 1:]
        b = v.T @ (e - e.mean()) / len(e)
        H = s.K * (g @ g.transpose(0, 2, 1)).mean(0)
        M = H + damping * np.diag(H.diagonal() + 1e-10)
        n = len(amp)
        C = M[:n, :n]
        D = M[:n, n:]
        A = M[n:, n:]
        resp = np.linalg.solve(C, D)
        Schur = A - D.T @ resp
        alt = -np.linalg.solve(C, b[:n])
        t = -np.linalg.solve(Schur, b[n:] + D.T @ alt)
        step = np.r_[alt - resp @ t, t]
        # One amplitude then orbital block sweep on the same frozen quadratic.
        sweep = np.r_[alt, -np.linalg.solve(A, b[n:] + D.T @ alt)]
        sweep *= min(0.82, 0.32 / max(1.0e-10, np.std(v @ sweep)))
        rate = min(0.82, 0.32 / max(1.0e-10, np.std(v @ step)))
        return dict(
            sweep=sweep,
            step=step * rate,
            alt=alt,
            schur=Schur,
            rate=rate,
            predicted=-2 * rate * b @ step - rate**2 * step @ H @ step,
            condition=np.linalg.cond(M),
        )

    out = update(f, e, 0.04)
    out["halves"] = [
        update(u, v, 0.04)["step"] for u, v in zip(np.split(f, 2), np.split(e, 2))
    ]
    out["ridge"] = update(f, e, 0.15)["step"]
    # Held-out finite steps. No one-sided energy estimate for a nodal change.
    x = bank["x"][12:, ::3].reshape(-1, s.n, s.d)
    e = bank["rows"][12:, ::3, 4].ravel()
    p = s.p.copy()
    z = s.ev(x)
    for mode in ["joint", "amplitude"]:
        s.p[:] = p
        if mode == "joint":
            s.p[idx] += out["step"]
        else:
            s.p[amp] += 0.82 * out["alt"]
        y = s.ev(x)
        u = y[:, 0] - z[:, 0]
        w = np.exp(2 * (u - u.max()))
        check = dict(
            sd=u.std(),
            ess=w.mean() ** 2 / (w @ w / len(w)),
            signChanges=(y[:, 1] != z[:, 1]).sum(),
        )
        if mode == "amplitude":
            check["pinnedIBPGain"] = e.mean() - np.average(
                e + s.K * ((y[:, 5:] - z[:, 5:]) ** 2).sum(1), weights=w
            )
        out[mode] = check
    if tag == "fitspin":
        alt = p.copy()
        alt[idx] += out["sweep"]
        save("block", dict(p=alt, source=key))
    p[idx] += out["step"]
    out.update(p=p, idx=idx, key=key, seconds=time.monotonic() - start)
    save(tag, out)
    print(
        tag,
        out["predicted"],
        out["step"],
        out["joint"],
        out["amplitude"],
        out["seconds"],
        flush=True,
    )


if __name__ == "__main__":
    fit(*sys.argv[1:])
