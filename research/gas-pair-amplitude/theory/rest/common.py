"""What the tests in this folder share: the verifier state with a hook, the pair amplitudes of a state file, samples of the engine, and the forecast of a gain from forces."""
import pathlib, sys, types
import numpy as np

HERE = pathlib.Path(__file__).resolve(); STATE = HERE.parents[4] / "qmbl-heg3d-pair-amplitude"
sys.path[:0] = [str(HERE.parents[1]), str(STATE)]


def state(values=False, extra=None):
    """state.py as it is, but build() also returns X, Z and 1 + P (values), or adds extra(r) = (dU, dX) to the pair function and to the backflow coordinates."""
    src = (STATE / "state.py").read_text()
    def sub(a, b):
        nonlocal src
        assert src.count(a) == 1, a
        src = src.replace(a, b)
    if values: sub("return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P))", "return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P)), X, Z, P")
    if extra: sub('U, X, Z, axis, unlike = sums(w, q["v"], q["a"], r);', 'U, X, Z, axis, unlike = sums(w, q["v"], q["a"], r); dU, dX = EXTRA(r); U, X = U + dU, X + dX;')
    m = types.ModuleType("state_test"); m.EXTRA = extra; exec(compile(src, "state.py", "exec"), m.__dict__); return m


def amplitudes(lattice, up, down, rs, path, top=14):
    """waves q, pair amplitude F0 and backflow y per type of pair (like, unlike) and star, and the screening shift sqrt(e^2 + 3 rs) - e"""
    from motion import Pairs, Motion
    P = Pairs(lattice, up, down, rs, path, top); n = P.n; return P, P.q[:n], P.f[:, :n, 0], P.f[:, :n, 1], Motion(P).shift[:n]


def samples(path, n_el, count):
    """samples of `engine/energy ... dump`: coordinates in units of rs, local energy of the whole cell, weight"""
    d = np.fromfile(path).reshape(-1, 3 * n_el + 4); d = d[np.linspace(0, len(d) - 1, count).astype(int)]; return d[:, :3 * n_el], d[:, 3 * n_el], d[:, 3 * n_el + 1]


def forecast(o, B, e_loc, w, curve, n_el, parts=8):
    """gain of ln psi + a o at the best a, from the force <o E_L>; what the state's own numbers (columns of B) can do is taken out first, fitted on the other parts.
    curve: kinetic energy that the change costs per spread^2. Returns spread, spread left, gain and its error (e-6 Ha per electron), a."""
    h = np.arange(len(o)) * parts // len(o); res = []
    for q in range(parts):
        W = w * (h != q); W = W / W.sum(); C = np.clip(B, *np.quantile(B, (.001, .999), axis=0)); C = C - W @ C; C = C / (np.sqrt(W @ C**2) + 1e-12)
        k = np.linalg.solve((C * W[:, None]).T @ C + 1e-3 * np.eye(C.shape[1]), (C * W[:, None]).T @ (o - W @ o)); V = w * (h == q); V = V / V.sum()
        d = o - C @ k; d = d - V @ d; res.append((V @ (d * (e_loc - V @ e_loc)), V @ d**2, V @ (o - V @ o)**2))
    r = np.array(res); g, s, s0 = r.mean(0); dg = r[:, 0].std(ddof=1) / parts**.5
    return s0**.5, s**.5, (g * g - dg * dg) / curve / s / n_el * 1e6, 2 * abs(g) * dg / curve / s / n_el * 1e6, -g / curve / s
