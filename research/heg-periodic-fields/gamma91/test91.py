# SPDX-License-Identifier: Apache-2.0
"""Export a native Gamma trial and compare the standalone JAX state on fixed points."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from scipy.special import erfc

import jax91
from jax91 import L, N, RS, SITE, UNIT

INSTANCE = dict(model="HEG2D", lattice="triangular", n_sites=N,
                params=dict(N_up=N, N_dn=0, rs=RS, twist="Gamma"))


def checkpoint(state):
    """Collapse the native density interpolation to a frozen list of products."""
    np.testing.assert_allclose(state.L, L, atol=1.e-12, rtol=0.)
    np.testing.assert_allclose(state.site, SITE, atol=1.e-12, rtol=0.)
    assert (state.n, state.rs) == (N, RS)
    p = state.p.copy()
    assert p.shape == (105,) and p[0] > 0 and p[40] > 0
    assert p[99] == N and 0 < p[100] <= 6 and not p[101:104].any() and p[104] == 1
    assert np.isfinite(p).all() and state.elastic is None
    result = {"p": p}
    basis = state.basis
    if not np.any(state.w):
        return result
    g = np.asarray(basis.g)
    pos = np.flatnonzero((g[:, 0] > 0) | ((g[:, 0] == 0) & (g[:, 1] > 0)))
    assert 2*len(pos) == len(g)
    lookup = {tuple(g[j]): i for i, j in enumerate(pos, 1)}
    lookup.update({tuple(-g[j]): i for i, j in enumerate(pos, len(pos)+1)})
    reindex = [lookup[tuple(k)] for k in g] + [0]
    waves = basis.q[pos]
    full_q = np.vstack((np.zeros(2), waves, -waves))
    np.testing.assert_allclose(full_q[reindex[:-1]], basis.q, atol=1.e-12, rtol=0.)
    np.testing.assert_allclose(waves @ L.T / (2*np.pi), g[pos], atol=1.e-12, rtol=0.)
    coeff = {}
    for (i, a, b, c), z in zip(basis.term, basis.coef, strict=True):
        key = tuple(sorted((reindex[a], reindex[b], reindex[c])))
        coeff[key] = coeff.get(key, 0.) + state.w[i] * z
    indices = np.array(list(coeff), dtype=np.int32)
    np.testing.assert_allclose(full_q[indices].sum(1), 0., atol=1.e-12)
    result.update(waves=waves, indices=indices, coeff=np.array(list(coeff.values())))
    return result


def ewald(x, split):
    """2D neutral 1/r Ewald sum in Cartesian bohr, with both signs of G retained."""
    cell = RS * L
    area = np.linalg.det(cell)
    a = split / cell[0, 0]
    points = x * RS
    dx = points[:, None] - points[None, :]
    dx -= np.rint(dx @ np.linalg.inv(cell)) @ cell
    ix = np.triu_indices(N, 1)
    real = 0.
    for i in range(-3, 4):
        for j in range(-3, 4):
            offset = np.array([i, j]) @ cell
            r = np.linalg.norm(dx[ix] + offset, axis=1)
            real += (erfc(a*r)/r).sum()
            if i or j:
                s = np.linalg.norm(offset)
                real += .5 * N * erfc(a*s) / s
    m = np.mgrid[-18:19, -18:19].reshape(2,-1).T
    q = m[m.any(1)] @ (2*np.pi*np.linalg.inv(cell).T)
    norm = np.linalg.norm(q, axis=1)
    rho = np.exp(1j * (points @ q.T)).sum(0)
    reciprocal = np.pi/area * ((erfc(norm/(2*a)) / norm) @ abs(rho)**2)
    self_bg = -N*a/np.sqrt(np.pi) - N**2*np.sqrt(np.pi)/(area*a)
    return (real + reciprocal + self_bg) * 1.e6 / N


def points(bank, seed):
    rng = np.random.default_rng(seed)
    x = SITE + rng.normal(size=SITE.shape) * .265
    cases = {"jitter": x, "swap": x.copy(), "wrap": x.copy(),
             "primitive": x+UNIT[1], "close": x.copy()}
    cases["swap"][[2, 57]] = x[[57, 2]]
    cases["wrap"] += rng.integers(-2, 3, size=x.shape) @ L
    cases["close"][1] = x[0] + [.14, -.08]
    if bank:
        with np.load(bank, allow_pickle=False) as f:
            xb, rows = f["x"], f["rows"]
            assert xb.shape[2:] == (N, 2) and rows.shape[:2] == xb.shape[:2]
            cases["start"] = xb[0, 0]
            cases["late"] = xb[-1, -1]
            cases["maxBalance"] = xb[np.unravel_index(abs(rows[..., 3]).argmax(), xb.shape[:2])]
    return cases


def trace_fn(apply):
    def logabs(p, x):
        sign, value = apply(p, x[None, :])
        return value[0], sign[0]

    @jax.jit
    def trace(p, x):
        # x is flattened in bohr. Only the comparison outputs are scaled.
        (value, sign), g = jax.value_and_grad(logabs, argnums=1, has_aux=True)(p, x)
        _, tangent = jax.linearize(jax.grad(lambda t: logabs(p, t)[0]), x)
        def add(i, v):
            return v + tangent(jax.nn.one_hot(i, 2*N, dtype=x.dtype))[i]
        lap = jax.lax.fori_loop(0, 2*N, add, jnp.asarray(0., dtype=x.dtype))
        return jnp.stack((value, sign, lap * RS**2)), g * RS
    return trace


def capped(state, x, spec):
    """Rebuild a smooth ceiling using two ordinary native evaluations."""
    top, beta, inner = spec
    p = state.p.copy()
    try:
        state.p[42:73] = 0.
        base = state.ev(x, 2)
        state.p[42:73] = p[42:73] * (2./inner)
        delta = (state.ev(x, 2) - base) * (inner/2.)
    finally:
        state.p[:] = p
    arg = beta * (delta[:, 0] - top)
    slope = np.exp(-np.logaddexp(0., arg))
    base[:, 0] += delta[:, 0] - np.logaddexp(0., arg) / beta
    base[:, 2] += slope * (delta[:, 2] - beta * (1. - slope) *
                           (delta[:, 5:]**2).sum(1))
    base[:, 5:] += slope[:, None] * delta[:, 5:]
    return base


def evaluate(args):
    from crystal91 import Crystal91
    begin = time.monotonic()
    state = Crystal91(args.fit)
    params = checkpoint(state)
    if args.cap:
        top, beta, inner = args.cap
        assert beta > 0 and inner > 0
        params.update(ceiling=np.array([top, beta]), inner=np.array(inner))
    result = dict(fit=args.fit, cap=args.cap, bank=args.bank, seed=args.seed,
                  rings=args.rings, jax=jax.__version__, errors={})
    if args.save:
        with Path(args.save).open("xb") as f:
            np.savez(f, **params)
        result["sha256"] = hashlib.sha256(Path(args.save).read_bytes()).hexdigest()
        with np.load(args.save, allow_pickle=False) as f:
            params = dict(f)
    params = jax.tree_util.tree_map(jnp.asarray, params)
    cases = points(args.bank, args.seed)
    if args.rings is not None:
        import transl91
        cases["translated"] = cases["jitter"] + np.array([.29, .54]) @ UNIT
        def single(p, x):
            return transl91.project(x.reshape(N, 2) / RS, UNIT,
                                   lambda u: jax91.pinned(p, u), jnp, args.rings)
        apply = jax.vmap(single, in_axes=(None, 0))
    else:
        apply = jax91.build(INSTANCE)
    x = np.stack(list(cases.values()))
    if args.rings is not None:
        z = transl91.native(state, x, 2, args.rings, eps=5.e-6)
    elif args.cap:
        z = capped(state, x, args.cap)
    else:
        z = state.ev(x, 2)
    assert np.all(abs(z[:, 1]) == 1)
    batch = x.reshape(len(x), -1) * RS
    signs, logs = map(np.asarray, jax.jit(apply)(params, batch))
    result["sign"] = bool(np.array_equal(signs, z[:, 1]))
    result["batchMaxLog"] = float(np.max(abs(logs - z[:, 0])))
    trace = trace_fn(apply)
    jets = {}
    for (name, point), ref, physical in zip(cases.items(), z, batch, strict=True):
        row, g = map(np.asarray, trace(params, physical))
        value, sign, lap = row
        jets[name] = (row, g)
        t = -5.e5 * (lap + g @ g) / (N * RS**2)
        tn = state.kinetic(ref[None])[0]
        v, v2 = ewald(point, 3.65), ewald(point, 5.75)
        err = dict(sign=abs(sign-ref[1]), log=abs(value-ref[0]),
                   grad=np.max(abs(g-ref[5:])), lap=abs(lap-ref[2]),
                   ewald=abs(v-ref[4]), split=abs(v-v2), kinetic=abs(t-tn),
                   energy=abs((t+v)-(tn+ref[4])))
        result["errors"][name] = dict(E=t+v, T=t, V=v, **err)
        print(name, {k: float(u) for k,u in err.items()}, flush=True)
    ref, grad = jets["jitter"]
    sym = {}
    for name in ("swap", "wrap", "primitive", "translated"):
        if name not in jets:
            continue
        row, g = jets[name]
        expected = grad.copy().reshape(N, 2)
        if name == "swap":
            expected[[2, 57]] = expected[[57, 2]]
        sym[name] = max(abs(row[1] - (-1 if name == "swap" else 1)*ref[1]),
                        abs(row[0] - ref[0]), abs(row[2] - ref[2]),
                        np.max(abs(g - expected.ravel())))
    result.update(symmetry=sym, seconds=time.monotonic()-begin,
                  peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    limits = dict(sign=0., log=1.e-7, grad=1.e-7, lap=3.e-5, ewald=1.e-6,
                  split=1.e-7, kinetic=1.e-4, energy=1.e-4)
    result["limits"] = limits
    result["passed"] = bool(
        result["sign"] and result["batchMaxLog"] < 1.e-7
        and max(sym.values()) < 1.e-6
        and all(row[k] <= v for row in result["errors"].values()
                for k, v in limits.items()))
    if args.json:
        Path(args.json).write_text(json.dumps(result, indent=1, allow_nan=False,
                                   default=lambda a:a.tolist()) + "\n")
    print("passed", result["passed"], "seconds", result["seconds"],
          "sha256", result.get("sha256"), flush=True)
    if not result["passed"]:
        raise SystemExit(1)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fit", help="Model name in day/data")
    parser.add_argument("--bank", help="Optional path to a pinned 91-electron bank")
    parser.add_argument("--save", help="New checkpoint path. Existing files are protected")
    parser.add_argument("--json", help="Diagnostic output path")
    parser.add_argument("--seed", type=int, default=911400)
    trial = parser.add_mutually_exclusive_group()
    trial.add_argument("--rings", type=int, choices=(0, 1),
                       help="Check the separate transl91 state instead of pinned")
    trial.add_argument("--cap", type=float, nargs=3, metavar=("TOP","BETA","INNER"),
                       help="Check a distinct capped trial with this second gate")
    args = parser.parse_args()
    if args.rings is not None and args.save:
        parser.error("The translation wrapper is a separate evaluator. Export pinned without --rings.")
    evaluate(args)
