"""Bridge between the JAX parameter set and the C++ engine, and the start from published pair polynomials."""

import numpy as np, fn, jstate as js, pairshape as ps


def engine(P, rs):
    P = {k: np.asarray(v, float) for k, v in P.items()}
    b = np.zeros(76)
    p, ps = (np.concatenate([P[k], np.zeros(8 - len(P[k]))]) for k in ("p", "ps"))
    b[32:36], b[68:72] = p[:4], p[4:]
    b[36:50] = P["u"].ravel()
    b[50:64] = P["h"].ravel()
    b[64:68], b[72:76] = ps[:4], ps[4:]
    f = np.concatenate([np.concatenate([P["fg"], P["fv"], P["ft"]], 1).ravel(), P["fs"], [P["f0"]]])
    c = np.zeros(64)
    c[14:17] = P["orb"]
    c[17], c[18] = P["flow"]
    c[40] = 1
    return fn.State(rs, b, f, c, 1)


def from_polynomials(s, L):
    """least-squares start: smooth pair functions close to those of a published state (kinks at half the box removed)"""
    P = js.init()
    g = np.linspace(-0.5, 0.5, 121) * L
    X = np.stack(np.meshgrid(g, g), -1).reshape(-1, 2)
    r = np.sqrt((X**2).sum(1))
    k = 2 * np.pi / L
    v = 1 - np.cos(k * X)
    t = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    E = np.exp(-t[:, None] / js.PW**2)
    w = np.clip(1 - np.exp(-((r / 0.8) ** 4)), 1e-3, 1)
    for sp in (0, 1):
        for e, nm in ((0, "u"), (1, "h")):
            y = ps.poly(s, sp, e, r) * (1 if e == 0 else 1 + s.c[sp])
            y = y - (s.rs / (3.0 if sp == 0 else 1.0)) * r * np.exp(-r * r) if e == 0 else y
            A = np.c_[E, np.ones(len(X))] if e == 0 else E
            R = 1e-3 * np.sqrt(len(X)) * np.eye(A.shape[1]) * w.std()
            q = np.linalg.lstsq(np.r_[A * w[:, None], R], np.r_[y * w, np.zeros(A.shape[1])], rcond=None)[0]
            P[nm][:, sp] = q[:7]
            if e:
                P[nm][[1, 2, 3, 4], sp] += s.c[2:10].reshape(4, 2)[:, sp]
    F = s.f[:32].reshape(4, 8)
    P.update(
        p=s.b[32:36].copy(),
        fg=F[:, :2].copy(),
        fv=F[:, 2:5].copy(),
        ft=F[:, 5:].copy(),
        fs=s.f[32:40].copy(),
        f0=s.f[40],
        orb=s.c[14:17].copy(),
        flow=s.c[17:19].copy(),
    )
    return P


if __name__ == "__main__":
    import jax, jax.numpy as jnp, base42

    N = fn.N
    C = js.Cell(N, 30)
    s0 = fn.load("nodes/params-26_30.npz") if N == 26 else base42.state(0)
    P = from_polynomials(s0, fn.L)
    r = np.random.default_rng(0)
    Q = {k: v + 0.02 * r.normal(size=np.shape(v)) for k, v in P.items()}
    s = engine(Q, 30)
    x = fn.start(4, 1)
    x = s0.vmc(x, 1, 1500, 1, 1, 0.12)[0][:, 0]
    a = jax.vmap(lambda y: js.local(C, Q, y))(jnp.asarray(x.reshape(-1, N, 2)))
    o, g = s.ev(x)
    print(
        "engine vs JAX: log",
        np.abs(o[:, 0] - a["val"] - (o[0, 0] - a["val"][0])).max(),
        "gradient",
        np.abs(g - np.asarray(a["grad"]).reshape(len(x), -1)).max(),
        "E_L",
        np.abs(o[:, 4] - a["E"]).max(),
    )
    s = engine(P, 30)
    xs, o, ac = s.vmc(fn.start(64, 5), 5, 3000, 100, 30, 0.13 if N == 26 else 0.1)
    print(
        "smooth start: E %.1f +- %.1f" % fn.mean_se(o[..., 4]),
        "sd",
        o[..., 4].std(),
        "(polynomial parent about",
        -31943 if N == 26 else -31841,
        ")",
    )
