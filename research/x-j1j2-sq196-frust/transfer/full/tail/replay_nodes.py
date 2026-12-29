"""Rebuild local energies from the frozen JAX amplitudes and explicit bond exchanges.

Run from transfer/full with the verifier on PYTHONPATH. Only the saved block
extremes and fixed comparators are evaluated. The trace's mean is untouched.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import jax
jax.config.update("jax_enable_x64", True)
import numpy as np
from qrec_verify import hamiltonians as H
from qrec_verify.spin_stability import read_trace

sys.path.insert(0, str(Path("..").resolve()))
import transferred


def signed_determinants(x, f):
    # Independent dense determinant of the projected host, including site parity.
    up = np.where(x > 0)[1].reshape(len(x), -1)
    dn = np.where(x < 0)[1].reshape(len(x), -1)
    mat = f[up[:, :, None], dn[:, None, :]]
    sign, logabs = np.linalg.slogdet(mat)
    return sign * (1 - 2 * (up.sum(axis=1) % 2)), logabs


def quantiles(rows):
    return {k: dict(zip(("p10", "median", "p90"), map(float, np.quantile(
        [r[k] for r in rows], [.1, .5, .9]))))
        for k in ("deviation", "condition", "abs_F", "cancellation", "host_gap", "full_gap")}


def evaluate(report):
    z = read_trace(report)
    inst = json.loads(Path("../instances/Heisenberg/shuriken_96_P.json").read_text())
    name = Path("../checks/c-shuriken_96-70219-weights.npz")
    p = dict(np.load(name, allow_pickle=False))
    if hashlib.sha256(Path(transferred.__file__).read_bytes()).hexdigest() != (
            "095f70f1b4a7ac87626a9348d1bf6483244ded5ece7d98e4c19dd7d9003e2fc1"):
        raise ValueError("unexpected JAX state")
    graph = H.spin_lattice(inst)
    K = np.zeros((96, 96))
    for i, j, _ in graph["nn"]:
        K[i, j] += graph["J1"]
        K[j, i] += graph["J1"]
    np.testing.assert_array_equal(K, p["K"])
    assert not graph["nnn"] or graph["J2"] == 0.
    f = p["f"]
    apply = jax.jit(transferred.build(inst))
    i, j = np.nonzero(np.triu(K, 1))
    e = z["energy"]
    med = np.median(e)
    results = []
    for idx, x in enumerate(z["x"]):
        active = np.flatnonzero(x[i] != x[j])
        l = len(active) + 1
        assert l <= 193 and x.sum() == 0 and len(x) == 96
        # A fixed shape keeps the JAX compile out of the per-witness loop.
        configs = np.tile(x, (193, 1))
        ids = np.arange(1, l)
        configs[ids, i[active]] *= -1
        configs[ids, j[active]] *= -1
        amp = np.asarray(apply(p, configs))[:l]
        if not np.isfinite(amp).all():
            raise ValueError("nonfinite amplitude")
        rel = np.exp(amp[1:] - amp[0])
        assert np.max(np.abs(rel.imag)) < 1.e-7
        diag = .125 * x @ K @ x
        local = (diag + .5 * rel.real.sum()) / 96
        chain, step = int(z["chain"][idx]), int(z["step"][idx])
        observed = e[chain, step]
        diff = amp[0] - z["logpsi"][idx]
        sign, lg = signed_determinants(configs[:l], f)
        if sign[0] == 0:
            raise ValueError("zero determinant at witness, host decomposition undefined")
        # Split the signed amplitude, relative to the unprojected-polynomial
        # (zeroth order) state, into constant, linear and quadratic terms.
        host_rel = sign[1:] * sign[0] * np.exp(lg[1:] - lg[0])
        host = diag + .5 * host_rel.sum()
        F = sign[0] * np.exp(amp[0].real - lg[0]) * np.cos(amp[0].imag)
        linear = -float(p["t"]) * (host - float(p["m"]))
        quadratic = F - 1. - linear
        condition = np.linalg.cond(f[np.ix_(x > 0, x < 0)])
        results.append(dict(block=1 + idx//2, group="extreme" if idx%2==0 else "first",
                           chain=chain, step=step, energy=float(observed), deviation=float(abs(observed-med)),
                           condition=float(condition), abs_F=float(abs(F)), linear=float(linear),
                           quadratic=float(quadratic), F=float(F),
                           cancellation=float(abs(F)/(1.+abs(linear)+abs(quadratic))),
                           host_gap=float(1./np.sqrt(np.mean(host_rel**2))),
                           full_gap=float(1./np.sqrt(np.mean(rel.real**2))),
                           error=float(abs(observed-local)), log_error=float(abs(diff.real)),
                           phase_error=float(abs(np.angle(np.exp(1j * diff.imag))))))
    maxima = {k: max(r[k] for r in results) for k in ("error", "log_error", "phase_error")}
    return dict(report=report, configurations=len(results), max_errors=maxima,
                passed=bool(maxima["error"] < 1.e-7 and maxima["log_error"] < 1.e-6
                            and maxima["phase_error"] < 1.e-6),
                groups={k: quantiles([r for r in results if r["group"] == k]) for k in ("extreme", "first")},
                rows=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report")
    parser.add_argument("out")
    args = parser.parse_args()
    result = evaluate(args.report)
    Path(args.out).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["configurations"], result["max_errors"])
    if not result["passed"]:
        sys.exit(1)
