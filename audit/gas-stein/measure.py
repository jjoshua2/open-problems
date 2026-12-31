"""Re-evaluate the strict spatial score on archived BCC positions. No sampling."""

import ctypes as C
import json
from pathlib import Path
from time import monotonic

import numpy as np
from engine import Engine
from frozen import digest
from read_energy import BCC, bank, check_positions, directory, read
from states30 import load

NR, NS = 12, 10


def make(cell):
    assert cell.dim == 3 and np.allclose(cell.box, cell.box[0])
    assert np.allclose(cell.points / cell.box, [[0] * 3, [0.5] * 3])
    k = np.ascontiguousarray(cell.k[cell.k2 <= cell.shells[NS - 1]], dtype=float)
    sh = np.searchsorted(cell.shells, np.round(np.sum(k * k, axis=1), 8)).astype(
        np.int32
    )
    assert np.array_equal(np.unique(sh), np.arange(NS))
    fun = C.CDLL("./fields.so").fields
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    fun.argtypes = (
        [C.c_int] * 5
        + [C.c_double] * 2
        + [d, np.ctypeslib.ndpointer(np.int32), d, d, d]
    )
    fun.restype = None

    def evaluate(x, g):
        assert x.shape == g.shape and x.ndim == 3 and x.shape[-1] == 3
        out = np.empty((len(x), NR + NS))
        fun(len(x), x.shape[1], NR, NS, len(k), cell.box[0], cell.rc, k, sh, x, g, out)
        assert np.isfinite(out).all()
        return out

    def reference(x):
        # Independent explicit vector fields, particle x dimension x feature.
        v, r2 = cell.nearest(x[:, None] - x[None, :], np)
        t = np.minimum(r2 / cell.rc**2, 1.0)
        f = (1 - t[..., None]) ** 2 * np.cos(np.pi * t[..., None] * np.arange(NR))
        pair = np.einsum("ijd,ijm->idm", v, f)
        phase = x @ k.T
        vals = np.sin(phase[:, None] - phase[None, :]).sum(axis=1)
        shell = np.einsum("ik,kd,km->idm", vals, k, np.eye(NS)[sh])
        return np.concatenate([pair, shell], axis=2)

    def test(x, g):
        x, g = x[:1].copy(), g[:1].copy()
        # Finite-difference the explicit field on a subset and check the score contraction.
        u = x[:, :7].copy()
        v = g[:, :7].copy()
        base = evaluate(u, v)[0]
        deriv = np.zeros_like(base)
        for j in range(u.size):
            h = np.zeros_like(u[0])
            h.flat[j] = 1e-5
            diff = (reference(u[0] + h) - reference(u[0] - h)) / (2e-5)
            deriv += diff.reshape(-1, NR + NS)[j]
        expected = deriv + 2 * np.einsum("ij,ijm->m", v[0], reference(u[0]))
        np.testing.assert_allclose(base, expected, atol=3e-6, rtol=2e-8)
        original = evaluate(x, g)
        x[0, 0] += cell.points[1]
        x[0, 2, 1] -= cell.box[1]
        moved = evaluate(x + 0.217, g)
        np.testing.assert_allclose(moved, original, atol=1e-8, rtol=0)
        return {
            "max_div_score_error": float(abs(base - expected).max()),
            "max_period_error": float(abs(original - moved).max()),
            "waves": len(k),
        }

    return evaluate, test


def measure(seed):
    gate = read("native.json")
    assert gate["passed"] and gate["trial"] == digest("joint.npz")
    meta, saved = bank(seed, verify_positions=False)
    for k in ("engine", "state", "trial"):
        assert gate[k] == meta[k]
    instance, params = load(100)
    p = params["parent"] if seed == BCC[0] else dict(np.load("joint.npz"))
    E = Engine(instance, p, "double")
    assert gate["binary"] == digest(E.lib._name)
    evaluate, test = make(E.cell)
    begin = monotonic()
    elapsed = np.zeros(2)
    worst = np.zeros(2)
    parts = []
    for block in range(16):
        key = f"{seed}-{block * 256:04d}"
        with np.load(directory(seed) / (key + ".npz")) as z:
            x = check_positions(seed, key, z)
        assert x.shape == (128, 64, 192)
        w = x.reshape(-1, 192)
        a = monotonic()
        l, s, g, _ = E.run(p, w, 1)
        b = monotonic()
        assert (abs(s) == 1).all() and np.isfinite(g).all()
        y = saved["rows"][block * 128 : (block + 1) * 128].reshape(-1, 4)
        e = (g * g).sum(1) * 5e5 / 64
        worst = np.maximum(worst, [abs(l - y[:, 1]).max(), abs(e - y[:, 3]).max()])
        assert worst[0] < 1e-6 and worst[1] < 1e-4, worst
        u, v = (w / 100).reshape(-1, 64, 3), (g * 100).reshape(-1, 64, 3)
        if not block:
            checks = test(u, v)
        start = monotonic()
        part = evaluate(u, v)
        elapsed += [b - a, monotonic() - start]
        parts.append(part.reshape(128, 64, -1))
        print(seed, block, elapsed, worst, flush=True)
    fields = np.concatenate(parts)
    np.save(f"{seed}.npy", fields)
    out = dict(
        seed=seed,
        **checks,
        sha256=digest(f"{seed}.npy"),
        max_log=worst[0],
        max_grad_kinetic=worst[1],
        gradient_seconds=elapsed[0],
        field_seconds=elapsed[1],
        total_seconds=monotonic() - begin,
    )
    Path(f"{seed}.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    for seed in BCC:
        measure(seed)
