"""The numbers of the pair-motion state (qmbl-heg2d-pair-motion/train/model.py) for any balanced closed-shell square from one shared set.

A cell's numbers are linear in the shared ones: theta(N, rs) = B_c (sum_b phi_b(N, rs) Q_b) + b_c.  B_c and b_c hold what is known (the rules of train/carry.py):
- the shared numbers are those of one large cell (REF).  Radial functions keep their shape in units of rs, and their weights are fitted to the cut of the cell at hand;
- what enters the exponent goes like sqrt(rs), the contact term is exact;
- waves are functions of |k| rs, given at knots.  Waves carry what the shorter cut takes from the radial functions, in the pair function and in the backflow;
- lifts are the 12 numbers of state.law, the same at every size;
- the sum over pairs is counted from its mean, so that its weights mean the same at every size (`Law.bracket`).  An error of this mean is multiplied by N and can turn the sign of the factor, so energy.py
  measures it in the cell at hand.
What is not known is phi: 1, s, s^2 with s = log(rs / 30) for the pair functions, waves and all outputs of the networks, and 1, s for the inner weights of the networks.
Law(bracket, wide=True) adds s^3 to the first group and s^2 to the second, for rs 4.5 to 55.  Law(bracket, sizes=True) adds v = 42 / N - 1 to the first group.  It fits the trained sizes and spoils larger ones, so it is off."""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("PAIR_MOTION", os.path.join(HERE, "../../qmbl-heg2d-pair-motion/train")))
from vmc import *  # noqa: E402  (numpy, jax, model, engine)
from state import LAW_B, LAW_S  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from scipy.special import j0  # noqa: E402

REF, RS0, N0, LAYERS, K, NPW = 58, 30.0, 42, 3, 10, 6
KNOTS = np.array([0.46, 0.55, 0.7, 0.9, 1.15, 1.5, 2.1])  # |k| rs; the longest trained wave (58 electrons) sets the value for all longer ones
WAVES = ("pw", "pwb", "sw", "swb")
PAIRS = ("f0", "f2", "e0", "e2", "cl", "cq")
INNER = tuple("ws wv wt P Q Pt Qt X1 X2 X3 W b".split())
R = np.linspace(0.01, 9.6, 1500)
DR = R[1] - R[0]


def config(N, rs):
    return dict(layers=LAYERS, K=K, npw=NPW, rs=float(rs), nup=N // 2, ndn=N // 2)


def cut(c):
    return np.maximum(1 - (R / (c.L / 2)) ** 2, 0) ** 3


def basis(c):
    ok = R < c.L / 2
    B = np.zeros((len(R), K))
    B[ok] = np.asarray(radial0(jnp.asarray(R[ok] ** 2), c.L / 2, K))
    return B


def cusp(c, unlike):
    F = cuspF(c.rs)[unlike]
    return -(1.0 if unlike else 1 / 3) * c.rs * F * np.exp(-R / F) * cut(c)


def transform(k):
    """matrix of the 2D Fourier transform of a radial function at waves k"""
    return 2 * np.pi * j0(np.outer(k, R)) * R * DR


def shell(c):
    return np.sort(np.unique(np.round(np.linalg.norm(shells(c.L, NPW)[0], axis=1), 9)))


def hats(k, power):
    """values at waves k of a function given by its values times k^power at the knots, zero beyond the last"""
    return np.stack([np.interp(k, KNOTS, e, right=0.0) for e in np.eye(len(KNOTS))], 1) / k[:, None] ** power


class Fit:
    """weights of cell c that give the radial function of cell c1 (train/carry.py: fit)"""

    def __init__(s, B1, B2, w, ridge):
        A = B2 * w[:, None]
        M = A.T @ A
        s.H = np.linalg.solve(M + ridge * np.trace(M) / K * np.eye(K), A.T * w)  # weights from a function on the grid
        s.R = np.eye(K) + s.H @ (B1 - B2)


class Law:
    def __init__(s, bracket, sizes=False, wide=False):
        """bracket: mean of the sum over pairs per electron in physical weights (the sum over 1 + its mean).  sizes: with v.  wide: with s^3, and s^2 inside the networks"""
        s.bracket = float(bracket)
        s.ref = make_cfg(**config(REF, RS0))
        p = init_params(s.ref, pair="f0,f2,e0,e2", law_=True, spinwaves=True)
        s.shape = {k: np.shape(v) for k, v in p.items()}
        for k in WAVES:
            s.shape[k] = (len(KNOTS),)
        s.keys = sorted(s.shape)
        s.where, o = {}, 0
        for k in s.keys:
            n = int(np.prod(s.shape[k]))
            s.where[k] = slice(o, o + n)
            o += n
        s.n = o
        inner = np.zeros(o, bool)
        for k in s.keys:
            inner[s.where[k]] = k.rstrip("012") in INNER and k not in ("u1", "u2", "f0", "e0", "f2", "e2")
        every, outer = np.arange(o), np.where(~inner)[0]
        terms = [(0, every), (1, every), (2, outer)] + ([(3, outer)] if sizes else []) + ([(4, outer), (2, np.where(inner)[0])] if wide else [])
        s.own, s.phi = np.concatenate([a for _, a in terms]), np.repeat([i for i, _ in terms], [len(a) for _, a in terms])
        s.size = len(s.own)

    def functions(s, N, rs):
        """phi of every shared number"""
        t = np.log(rs / RS0)
        return np.array([1, t, t * t, N0 / N - 1, t**3])[s.phi]

    def cell(s, N, rs, bracket=None):
        """bracket: the mean of this cell where it was measured (energy.py: centred)"""
        c, c1 = make_cfg(**config(N, rs)), s.ref
        g = np.sqrt(rs / RS0)
        B1, B2 = basis(c1), basis(c)
        inside = np.where(R < c.L / 2, 1.0, 0.0) * np.sqrt(R) * np.clip(R / 0.8, 0, 1)
        fit = {0: Fit(B1, B2, inside, 2e-3), 1: Fit(B1, B2, inside * R, 2e-3), 2: Fit(B1, B2, inside * R**2, 2e-3), "u": Fit(B1, B2, inside, 1e-4)}
        kap = 1 / (1 - (s.bracket if bracket is None else bracket) * N)
        k2 = shell(c)
        FT = transform(k2)
        rows, const = {}, {}  # cell parameter -> list of (shared parameter, matrix)
        for k in s.keys:
            z = k.rstrip("012") if k not in ("u1", "u2", "f0", "f2", "e0", "e2", "X10", "X11", "X12", "X20", "X21", "X22", "X30", "X31", "X32") else k
            if k == "u":
                f = fit["u"]
                rows[k] = [(k, np.kron(np.eye(2), g * f.R))]
                const[k] = np.concatenate([f.H @ (g * cusp(c1, i) - cusp(c, i)) for i in (0, 1)])
            elif k in ("u1", "u2"):
                rows[k] = [(k, np.kron(np.eye(2), g * fit[0].R))]
            elif z in ("ws", "wv", "wt"):
                rows[k] = [(k, np.kron(np.eye(2), np.kron(fit[dict(ws=0, wv=1, wt=2)[z]].R, np.eye(s.shape[k][2]))))]
            elif z == "eta":
                rows[k] = [(k, np.kron(np.eye(2), fit[1].R))]
            elif z == "uh":
                rows[k] = [(k, g * np.eye(s.shape[k][0]))]
            elif k in ("f0", "f2", "e0", "e2"):
                rows[k] = [(k, kap * fit[0].R)]
            elif k == "cq":
                rows[k] = [(k, kap * np.eye(int(np.prod(s.shape[k]))))]
            elif k not in WAVES:
                rows[k] = [(k, sp.identity(int(np.prod(s.shape[k])), format="csr"))]
        # waves: the knots, and what the shorter cut takes from the radial functions
        lost = FT @ (B1 - B2 @ fit["u"].R)  # of the smooth part, per weight
        contact = [FT @ (g * cusp(c1, i) - cusp(c, i) - B2 @ (fit["u"].H @ (g * cusp(c1, i) - cusp(c, i)))) for i in (0, 1)]
        Y = lambda f: -np.cumsum((f * R[:, None])[::-1], 0)[::-1] * DR  # noqa: E731
        lost_b = FT @ (Y(B1) - Y(B2 @ fit[1].R))
        for k, sign in (("pw", 1), ("sw", -1)):
            rows[k] = [(k, g * hats(k2, 1.5)), ("u", g * np.c_[lost, sign * lost] / 2 / np.pi)]
            const[k] = (contact[0] + sign * contact[1]) / 2 / np.pi
        for k, sign in (("pwb", 1), ("swb", -1)):
            rows[k] = [(k, hats(k2, 1.0)), ("eta0", -np.c_[lost_b, sign * lost_b] / np.pi)]
        o = Cell(s, c, rows, const)
        o.kap = kap
        return o


class Cell:
    def __init__(s, law, c, rows, const):
        s.law, s.c, s.keys = law, c, sorted(rows)
        s.shape = {k: (rows[k][0][1].shape[0],) if k in WAVES else law.shape[k] for k in s.keys}
        B, b = [], []
        for k in s.keys:
            line = [None] * len(law.keys)
            m = int(np.prod(s.shape[k]))
            for i, j in enumerate(law.keys):
                line[i] = sp.csr_matrix((m, int(np.prod(law.shape[j]))))
            for j, A in rows[k]:
                line[law.keys.index(j)] = sp.csr_matrix(A)
            B.append(sp.hstack(line))
            b.append(const.get(k, np.zeros(m)))
        s.B, s.b = sp.vstack(B).tocsr(), np.concatenate(b)
        s.phi = law.functions(c.n, c.rs)

    def shared(s, Q):
        return np.bincount(s.law.own, s.phi * Q, s.law.n)

    def step(s, dQ):
        return s.B @ s.shared(dQ)

    def theta(s, Q):
        return s.step(Q) + s.b

    def params(s, v):
        o, i = {}, 0
        for k in s.keys:
            m = int(np.prod(s.shape[k]))
            o[k] = np.asarray(v[i : i + m]).reshape(s.shape[k])
            i += m
        return o


def bracket_mean(c, p, x):
    """median of 1 + the sum over pairs"""
    m = Model(c)
    p = {k: jnp.asarray(v) for k, v in p.items()}
    off = {**p, **{k: 0 * p[k] for k in PAIRS if k in p}}
    (s1, a1), (s2, a2) = jax.jit(jax.vmap(lambda x: (m.logpsi(p, x), m.logpsi(off, x))))(jnp.asarray(x))
    return float(np.median(np.asarray(s1 * s2 * jnp.exp(a1 - a2))))


def lift(f):
    """shared numbers from a trained state of one cell: train/carry.py brings it to the large cell, and the waves are read at the knots"""
    import subprocess
    import tempfile

    out = os.path.join(tempfile.mkdtemp(), "ref.npz")
    train = os.path.dirname(sys.modules["vmc"].__file__)
    subprocess.run([sys.executable, "carry.py", os.path.abspath(f), out, str(REF), str(REF // 2), str(RS0)], cwd=train, env={**os.environ, "LAW": "1", "NDEV": "1"}, check=True, stdout=subprocess.DEVNULL)
    from shared import load

    z, p = load(f + "@avg")
    c = make_cfg(**json.loads(str(z["cfg"])))
    m = bracket_mean(c, p, z["x"][:512])
    law = Law((m - 1) / m / c.n)
    z = np.load(out)
    k2, q, kap = shell(law.ref), {}, 1 / (1 - law.bracket * REF)
    for k in law.keys:
        v = z["p_" + k]
        if k in WAVES:
            A, d = hats(k2, 1.0 if k.endswith("b") else 1.5), np.diff(np.eye(len(KNOTS)), axis=0)
            v = np.linalg.solve(A.T @ A + 1e-4 * d.T @ d, A.T @ v)
        q[k] = v / kap if k in PAIRS else v
    print("mean of the bracket %.3f, per electron %.4f" % (m, law.bracket))
    Q = np.zeros(law.size)
    Q[: law.n] = np.concatenate([np.ravel(q[k]) for k in law.keys])  # the same at every size and density to begin with
    return law, Q
