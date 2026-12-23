"""Independent CPU-only BCC54 implementation. No trial-kernel imports in production."""

import ast
import itertools as it
import json
import time
from pathlib import Path

import numpy as np
import torch as t
from scipy.special import erfc, roots_legendre

t.set_num_threads(1)
t.set_num_interop_threads(1)
t.set_default_dtype(t.float64)
N, M = 54, 27
rs = 90
K = 500000 / (N * rs**2)
L = (4 * np.pi * N / 3) ** (1 / 3)
grid = np.array(list(it.product(range(3), repeat=3)))
sites = np.vstack((grid, grid + 0.5)) * L / 3
site = t.tensor(sites)
p = t.tensor(json.loads(Path("release/data/fits1.json").read_text())["p"])
# Direct rotations including both half-angle factors, with overintegration.
nodes, weights = roots_legendre(18)
c, s = np.sqrt((1 - nodes) / 2), np.sqrt((1 + nodes) / 2)
rotation = (
    t.tensor(np.array([[c, -s], [s, c]]).transpose(2, 0, 1))
    .repeat_interleave(M, 1)
    .repeat_interleave(M, 2)
)
qw = t.tensor(weights / 2)
widths = t.tensor([0.85, 1.2, 1.6, 2.15, 2.65, 3.04])


def stars():
    # Expand orbit representatives by all 48 signed permutations rather than
    # classifying all integer triangles. Count the designated Bragg leg once.
    data = json.loads(Path("follow/data/refine.json").read_text())
    modes = {(0, 0, 0): 0}
    terms = []
    for k, coef in zip(data["names"], data["weights"]):
        if k.startswith("pair"):
            a = np.array(list(map(int, k[4:])))
            seed = np.stack((a, -a, np.zeros(3, int)))
        else:
            seed = np.array(ast.literal_eval(k[3:])).T
        images = set()
        for perm in it.permutations(range(3)):
            for signs in it.product([-1, 1], repeat=3):
                z = seed[:, perm] * np.array(signs)
                if tuple(z[2] if z[2].any() else z[0]) < (0, 0, 0):
                    z = -z
                a, b, c = map(tuple, z)
                images.add((*sorted([a, b]), c))
        for term in sorted(images):
            line = [modes.setdefault(q, len(modes)) for q in term]
            terms.append((*line, coef))
    terms = np.array(terms)
    return (
        t.tensor(np.array(list(modes)), dtype=t.long),
        t.tensor(terms[:, :3].T, dtype=t.long),
        t.tensor(terms[:, 3]),
    )


indices, legs, coef = stars()


def density(x):
    # rho_0 is used as a placeholder for the absent leg of the quadratic terms.
    z = t.polar(t.ones_like(x), x * (2 * np.pi / L))
    powers = [t.ones_like(z), z]
    for k in range(4):
        powers.append(powers[-1] * z)
    a = t.stack([v.conj() for v in powers[1:][::-1]] + powers, 2)
    rho = (
        a[:, :, :, 0].index_select(2, indices[:, 0] + 5)
        * a[:, :, :, 1].index_select(2, indices[:, 1] + 5)
        * a[:, :, :, 2].index_select(2, indices[:, 2] + 5)
    ).sum(1)
    rho = t.cat([t.ones_like(rho[:, :1]), rho[:, 1:]], 1)
    r0, r1, r2 = [rho.index_select(1, k) for k in legs]
    return (r0 * r1 * r2).real @ coef


def amp(x):
    v = x[:, :, None] - x[:, None]
    v = v - L * t.round(v / L)
    r2 = v.square().sum(-1)
    h = (1 - r2 / 9).clamp_min(0) ** 3
    y = x + ((p[95] + p[96] * r2) * h).unsqueeze(-1).mul(v).sum(2)
    diff = y[:, :, None] - site
    d2 = (diff - L * t.round(diff / L)).square().sum(-1)
    cut = ((1 - 4 * d2 / L**2) / 0.36).clamp(0, 1)
    orbital = t.exp(-0.5 * p[0] * d2) * cut**3 * (10 - 15 * cut + 6 * cut**2)
    sign, logs = t.linalg.slogdet(rotation * orbital[:, None])
    shift = logs.max(1).values.detach()
    z = (sign * t.exp(logs - shift[:, None])) @ qw
    D = shift + t.log(abs(z))
    # unordered sums by masking the diagonal, retaining both directions
    r2 = r2 + 100 * t.eye(N)
    r = r2.sqrt()
    q = r[:, :, :, None] / widths
    J = 0.5 * (
        ((1 - q).clamp_min(0) ** 4 * (1 + 4 * q)) @ p[1:7]
        - 45 * 1.3 / 6 * (1 - r / 1.3).clamp_min(0) ** 6
    ).sum((1, 2))
    h = (1 - r2 / 9).clamp_min(0) ** 3
    a = r2 / 9 - 0.42
    dip = h[:, :, :, None] * v / 3
    # Traceless tensor dot products via Cartesian components.
    quad = (
        dip.unsqueeze(-1) * v.unsqueeze(-2) / 3
        - (h * r2 / 27)[..., None, None] * t.eye(3)
    ).flatten(3)

    def moments(u):
        w = u * a.unsqueeze(-1)

        def inner(u, v):
            return (u.sum(2) * v.sum(2)).sum((1, 2)) - (u * v).sum((1, 2, 3))

        return t.stack([inner(u, u), inner(u, w), inner(w, w)], 1)

    di = moments(dip)
    for i, offset, scale in [(13, 33, 1.0), (36, 66, 2.0)]:
        poly = p[i + 4]
        for j in range(3, -1, -1):
            poly = poly * a + p[i + j]
        f = 0.5 * (poly * h).sum((1, 2)) + p[offset] + di @ p[i + 10 : i + 13]
        if i == 36:
            f = f + moments(quad) @ p[56:59]
        f = f / scale
        h0 = f / t.sqrt(1 + f * f)
        J = J + scale * (t.asinh(f) + h0**3 / 6 + (7 * h0**5 / 40 if i == 36 else 0))
    return D + J + density(x), t.sign(z)


def ev(X):
    x = t.tensor(X, requires_grad=True)
    u, sgn = amp(x)
    grad = t.autograd.grad(u.sum(), x)[0]
    if not t.isfinite(grad).all():
        raise ValueError("bad gradient")
    return u.detach().numpy(), sgn.detach().numpy(), grad.numpy()


def save(k, v):
    Path("day/data/" + k + ".json").write_text(
        json.dumps(v, indent=1, default=lambda x: x.tolist(), allow_nan=False) + "\n"
    )


def check():
    from common import BCC, bank

    s = BCC("refine")
    X = bank("longRefine")[0][:, 2]
    a = s.ev(X, 2)
    print("basis", len(indices), len(coef), flush=True)
    u, sign, g = ev(X)
    print(
        "maxerr",
        abs(a[:, 0] - u).max(),
        abs(a[:, 1] - sign).max(),
        abs(a[:, 5:] - g.reshape(len(X), -1)).max(),
        flush=True,
    )
    for size in (1, 4, 8, 16):
        start = time.perf_counter()
        for i in range(10):
            ev(X[:size])
        print(size, (time.perf_counter() - start) / 10 / size, flush=True)


if __name__ == "__main__":
    check()

alpha = 3.35 / L
gg = np.array(list(it.product(range(-7, 8), repeat=3)))
g2 = (gg**2).sum(1)
gg = gg[(g2 > 0) & (g2 <= 47) & (gg @ np.array([1000, 20, 1]) > 0)]
q2 = (gg**2).sum(1) * (2 * np.pi / L) ** 2
cq = 4 * np.pi * np.exp(-q2 / (4 * alpha**2)) / (L**3 * q2)
bg = -N * alpha / np.sqrt(np.pi) - N * N * np.pi / (2 * alpha**2 * L**3)
images = np.array(list(it.product(range(-2, 3), repeat=3)))
dist = L * np.linalg.norm(images, axis=1)
dist = dist[dist > 0]
bg += 0.5 * N * np.sum(erfc(alpha * dist) / dist)
ii, jj = np.triu_indices(N, 1)


def potential(x):
    z = np.exp(
        (2j * np.pi / L) * x[:, :, None, :] * np.arange(-7, 8)[None, None, :, None]
    )
    rho = (
        z[:, :, gg[:, 0] + 7, 0] * z[:, :, gg[:, 1] + 7, 1] * z[:, :, gg[:, 2] + 7, 2]
    ).sum(1)
    V = bg + abs(rho) ** 2 @ cq
    d = x[:, ii] - x[:, jj]
    d = d / L - np.round(d / L)
    axes = [(d[:, :, j, None] + np.arange(-2, 3)) ** 2 for j in range(3)]
    # Image truncation at 5.96 Gaussian radii, with diagonal images above.
    r2 = (
        axes[0][:, :, :, None, None]
        + axes[1][:, :, None, :, None]
        + axes[2][:, :, None, None, :]
    ).reshape(len(x), -1)
    b, k = np.where(r2 < 3.2)
    r = L * np.sqrt(r2[b, k])
    return (
        (V + np.bincount(b, weights=erfc(alpha * r) / r, minlength=len(x)))
        * 1e6
        / (N * rs)
    )


def controls(x, g):
    # Zero integrals from periodic pair vector fields, no determinants or
    # second derivatives. g is the sum of both endpoint log gradients.
    d = x[:, ii] - x[:, jj]
    d -= L * np.rint(d / L)
    r = np.linalg.norm(d, axis=2)
    h = ((g[:, ii] - g[:, jj]) * d).sum(2)
    out = []
    for j in range(14):
        a = (j + 1) * 0.20
        u = np.maximum(0, 1 - r * r / 9)
        f = np.exp(-0.5 * ((r - a) / 0.2) ** 2)
        field = f * u**3
        slope = f * (-6 * r / 9 * u**2 - u**3 * (r - a) / 0.04)
        out.append(((6 + h) * field + 2 * r * slope).sum(1))
    # Gradients of low-q pair stars, half-plane.
    f = gg[(gg**2).sum(1) <= 14]
    q = f * (2 * np.pi / L)
    z = np.exp(1j * x @ q.T)
    rho = z.sum(1)
    vals = -2 * ((g @ q.T) * (z * rho[:, None].conj()).imag).sum(1) - 2 * (q * q).sum(
        1
    ) * (abs(rho) ** 2 - N)
    for k in sorted(set((f * f).sum(1))):
        out.append(vals[:, (f * f).sum(1) == k].sum(1))
    return K * np.stack(out, 1)


# Alternative primitive cell, with a broader wrapped-normal shift law.
cell = (L / 3) * np.array([[1, 0, 0], [0, 1, 0], [0.5, 0.5, 0.5]])
invc = np.linalg.inv(cell)
periods = np.array(list(it.product(range(-3, 4), repeat=3))) @ cell
sigma = 0.136


def projected(x, rng):
    b = len(x)
    u = rng.normal(scale=sigma, size=(b, 3)) @ invc
    u -= np.rint(u)
    uni = rng.random(b) < 0.015
    u[uni] = rng.uniform(-0.5, 0.5, size=(uni.sum(), 3))
    u = u @ cell
    prob = (
        0.015 / np.linalg.det(cell)
        + 0.985
        * np.exp(-0.5 * ((u[:, None] + periods) ** 2).sum(2) / sigma**2).sum(1)
        / (sigma * np.sqrt(2 * np.pi)) ** 3
    )
    anchors = np.array([-0.5, 0.0, 0.5])
    mix = np.array([0.12, 0.76, 0.12])
    mid = x - rng.choice(anchors, b, p=mix)[:, None, None] * u[:, None, :]
    logs, sg, grad = [
        np.stack(y) for y in zip(*[ev(mid + j * u[:, None, :]) for j in anchors])
    ]
    logden = np.logaddexp.reduce(2 * logs + np.log(mix[:, None]), axis=0)
    w = sg[0] * sg[2] * np.exp(logs[0] + logs[2] - logden) / prob
    kinetic = K * (grad[0] * grad[2]).sum((1, 2))
    V = potential(x)
    return np.c_[w, V + kinetic, kinetic, controls(x, grad[0] + grad[2])]


def unittest():
    from common import BCC, bank

    model = BCC("refine")
    x = bank("longRefine")[0][:, 2]
    a = model.ev(x, 2)
    u, sign, g = ev(x)
    v = potential(x)
    err = dict(
        amplitude=abs(a[:, 0] - u).max(),
        sign=abs(a[:, 1] - sign).max(),
        gradient=abs(a[:, 5:] - g.reshape(len(x), -1)).max(),
        potential=abs(a[:, 4] - v).max(),
    )
    assert max(err.values()) < 1e-7, err
    # Full autograd Hessian trace on positive and negative components.
    errs = []
    for j in [np.flatnonzero(sign == s)[0] for s in [-1, 1]]:
        y = t.tensor(x[j : j + 1], requires_grad=True)
        g1 = t.autograd.grad(amp(y)[0].sum(), y, create_graph=True)[0].flatten()
        lap = sum(
            t.autograd.grad(q, y, retain_graph=True)[0].flatten()[i].item()
            for i, q in enumerate(g1)
        )
        errs.append(K * abs(lap - a[j, 2]))
    assert max(errs) < 1e-6, errs
    err.update(lapEnergy=errs, rows=len(x), modes=len(indices) - 1, terms=len(coef))
    print(err, flush=True)
    save("oracleChecks", err)
