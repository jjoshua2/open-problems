"""Add spatial and residual-block tangents to the density solve."""

import resource
import sys
import time

from common import State, lib
from densities import Basis
from gram import gram
from fit2 import estimate
from plane import Plane, bank, data, np, out

# Smooth spin-independent amplitudes, then orbital precision and three radial flow strengths.
SCALAR = [
    *range(1, 10),
    *range(19, 24),
    *range(29, 32),
    39,
    *range(42, 47),
    *range(52, 55),
    *range(62, 65),
    72,
    *range(89, 95),
    98,
]
NODE = [0, 95, 96, 97]


def trial(d, fit):
    if d["spin"].startswith("gas"):
        from gas import Gas

        return Gas(d["n"], d["tw"], d["spin"], fit, d["rs"])
    return Plane(d["n"], d["tw"], d["spin"], fit, rs=d["rs"])


def envelope(d, fit):
    a = trial(d, fit)
    lib(a, "./work/day/scalar%s%d.so" % (getattr(a, "suffix", ""), d["n"]))
    return a


def row(z):
    return np.c_[z[:, 0], z[:, 5:]]


def deriv(a, x, idx):
    a0 = a.p[idx]
    eps = 2e-5
    try:
        a.p[idx] = a0 + eps
        u = State.ev(a, x)
        a.p[idx] = a0 - eps
        v = State.ev(a, x)
    finally:
        a.p[idx] = a0
    assert (u[:, 1] == v[:, 1]).all(), (idx, "tangent crossed a node")
    return (row(u) - row(v)) / (2 * eps)


def train(key, tag, stride=4, ridge=0.05, rate=0.85, limit=0.3, poly=0, full=0):
    stride = int(stride)
    ridge, rate, limit = map(float, (ridge, rate, limit))
    d = data(key)
    s = trial(d, d["fit"])
    a = envelope(d, d["fit"])
    assert list(s.p) == d["p"]
    assert d["rs"] == s.rs and d["valid"]
    assert not s.domain and s.elastic is None
    start = time.monotonic()
    X, y = bank("day/" + key)
    X = X[:, ::stride]
    E = y[:, ::stride, 4]
    spec = data(s.fit)["basis"] if s.fit else dict(cut=1.3, mesh=64)
    if int(full):
        spec = dict(spec, mesh=s.n)
    b = Basis(s.n, **spec)
    x = X.reshape(-1, s.n, 2)
    w0 = s.w if s.fit else 0.0
    if s.fit and b.names != s.basis.names:
        w0 = s.basis.expand(s.w, b)
        np.testing.assert_allclose(
            b.ev(x[:20], w0), s.basis.ev(x[:20], s.w), atol=1e-9, rtol=1e-10
        )
    e = E.ravel()
    idx = NODE[1:] if s.spin.startswith("gas") else NODE.copy()
    if int(poly):
        idx.extend([73, 75, 77, 79])
    nf = len(b.names)
    ns = nf + len(SCALAR)
    size = ns + len(idx)
    V = []
    G = np.zeros((size, size))
    overlap = np.zeros_like(G)
    H = np.zeros_like(G)
    control = 0
    maxgrad = []
    chunk = 64 if nf > 300 else 128
    for j in range(0, len(x), chunk):
        z = x[j : j + chunk]
        f = b.ev(z)
        v = np.empty((len(z), size, 1 + 2 * s.n))
        v[:, :nf, 0] = f[:, :, 0]
        v[:, :nf, 1:] = f[:, :, 2:]
        for m, i in enumerate(SCALAR):
            v[:, nf + m] = deriv(a, z, i)
        base = s.ev(z)
        for m, i in enumerate(idx):
            if i in NODE:
                v[:, ns + m] = deriv(s, z, i)
            else:
                # Same polynomial on every pair. Spin-specific terms are constrained equal.
                u = s.p[i]
                t = 1.0e-6
                s.p[[i, i + 8]] = u + t
                w = State.ev(s, z)
                s.p[[i, i + 8]] = u - t
                r = State.ev(s, z)
                s.p[[i, i + 8]] = u
                assert (w[:, 1] == r[:, 1]).all()
                v[:, ns + m] = (row(w) - row(r)) / (2 * t)
        if j == 0:
            orig = s.p.copy()
            step = np.random.default_rng(444).normal(size=len(SCALAR)) * 1.0e-6
            s.p[SCALAR] += step
            r = row(s.ev(z)) - row(base)
            s.p[:] = orig
            err = np.max(abs(r - np.einsum("j,ijk->ik", step, v[:, nf:ns])))
            assert err < 1.0e-5, err
            control = err
        V.append(v[:, :, 0].copy())
        g = np.ascontiguousarray(v[:, :, 1:])
        block = gram(g)
        G += block
        maxgrad.append(np.linalg.norm(g[:, ns:], axis=2).max(1))
        # Project the pole parallel to the score onto the smooth tangent at a zero.
        # For a simple zero, d_x O_i = -g O_i + O(1/r). Fade the cancellation
        # in only above typical score norms, using the exact unmodified metric as control.
        score = base[:, 5:]
        norm = (score * score).sum(1)
        taper = (norm / (norm + 18 * s.n)) ** 3
        # This diagnostic uses raw derivatives so depends on the normalization.
        g[:, ns:] += taper[:, None, None] * v[:, ns:, 0, None] * score[:, None, :]
        H += gram(g, block, len(idx))
    G *= s.K / len(e)
    H *= s.K / len(e)
    V = np.vstack(V)
    V -= V.mean(0)
    overlap = V.T @ V / len(V)
    beta = V.T @ (e - e.mean()) / len(e)

    def solve(M, damping):
        R = M + damping * np.diag(M.diagonal() + 1.0e-18)
        B = R[:ns, ns:]
        A = R[:ns, :ns]
        z = -np.linalg.solve(A, beta[:ns])
        y = np.linalg.solve(A, B)
        mat = R[ns:, ns:] - B.T @ y
        u = -np.linalg.solve(mat, beta[ns:] + B.T @ z)
        v = np.r_[z - y @ u, u]
        return v * min(rate, limit / np.std(V @ v)), z * min(
            rate, limit / np.std(V[:, :ns] @ z)
        )

    dw, amp = solve(G, ridge)
    alt = solve(H, ridge)[0]
    damp = solve(G, 0.2)[0]

    def model(w):
        p = s.p.copy()
        p[SCALAR] += w[nf:ns]
        p[idx] += w[ns:]
        if int(poly):
            p[81:89] = p[73:81]
        assert p[0] > 0 or s.spin.startswith("gas")
        return dict(
            params=p,
            w=w[:nf] + w0,
            sd=np.std(V @ w),
            pred=-2 * beta @ w - w @ G @ w,
            delta=w[nf:],
        )

    info = dict(
        train=key,
        spin=s.spin,
        n=s.n,
        tw=s.tw,
        rs=s.rs,
        parent=s.fit,
        basis=spec,
        names=b.names,
        ridge=ridge,
        rate=rate,
        limit=limit,
        subsample=stride,
        idx=SCALAR + idx,
        gradientTest=control,
        largest=np.quantile(np.concatenate(maxgrad), [0.5, 0.95, 0.99, 1]),
        nodeMetric=np.diag(G)[ns:],
        adjusted=np.diag(H)[ns:],
        nodeOverlap=np.diag(overlap)[ns:],
        damped=damp[ns:],
        pole=alt[ns:],
        seconds=time.monotonic() - start,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    for ext, w in [("", dw), ("Amp", np.r_[amp, np.zeros(len(idx))])]:
        r = model(w)
        out(tag + ext, {**info, **r})
        print(
            tag + ext,
            r["pred"],
            r["sd"],
            r["delta"][-len(idx) :],
            info["seconds"],
            flush=True,
        )


def score(key, tag):
    d = data(key)
    t = data(tag)
    assert t["train"] != key and d["spin"] == t["spin"] and d["valid"]
    if isinstance(t["train"], list):
        assert key not in t["train"]
    x, y = bank("day/" + key)
    a = trial(d, d["fit"])
    b = trial(d, tag)
    assert not a.domain and not b.domain
    # Scalar estimators require *all* node parameters to agree exactly.
    if np.array_equal(a.p[NODE + list(range(73, 89))], b.p[NODE + list(range(73, 89))]):
        a = envelope(d, d["fit"])
        b = envelope(d, tag)
        f = np.concatenate([b.ev(z) - a.ev(z) for z in x])
        result = estimate(y, np.c_[f[:, 0], f[:, 2], f[:, 5:]], a.K)
    else:
        v = []
        sign = 0
        for z in x[:, ::3]:
            u = a.ev(z)
            q = b.ev(z)
            sign += (u[:, 1] != q[:, 1]).sum()
            v.extend(q[:, 0] - u[:, 0])
        v = np.array(v)
        w = np.exp(2 * (v - v.max()))
        result = dict(
            sign=sign,
            count=len(v),
            sd=v.std(),
            ess=w.mean() ** 2 / (w * w).mean(),
            peak=w.max() / w.mean(),
        )
    out("jointScore_" + key + "_" + tag, result)
    print(key, tag, result, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "train":
        train(*sys.argv[2:])
    else:
        score(*sys.argv[2:])
