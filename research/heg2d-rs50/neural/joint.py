# SPDX-License-Identifier: Apache-2.0
"""Joint stochastic reconfiguration of the two neural corrections to bf2."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import train_backflow as tr
import baseline as base
import numpy as np

BASE = Path("bf2_frozen.npz")
HASH = "ce013157bf7b523e5354bb45b78eab25e1cb0f749b561ecf454428c4778caf30"
ORDER = ("uc", "ec", "p", "w", "bb", "a", "bc")
FIT = ("bc", "a", "bb", "w")  # Must match the joint log-derivative columns.


def load(path):
    with np.load(path, allow_pickle=False) as z:
        return {key: z[key].copy() for key in ORDER}


def reference():
    if hashlib.sha256(BASE.read_bytes()).hexdigest() != HASH:
        raise ValueError("Unexpected frozen reference")
    return load(BASE)


def update(params, energy, derivatives, rate, ridge):
    # Normalize the two parameter blocks separately, but keep the cross covariance.
    O = derivatives.reshape(energy.size, -1)
    O -= O.mean(0)
    floor = np.full(O.shape[1], .015)
    floor[:params["bc"].size] = .05
    scale = np.maximum(O.std(0), floor)
    Z = O / scale
    S = Z.T @ Z / len(Z)
    f = Z.T @ (energy.ravel() - energy.mean()) / len(Z)
    d = -rate * base.N * np.linalg.solve(S + ridge * np.eye(len(f)), f)
    length = np.sqrt(max(0., d @ S @ d))
    d /= scale
    # One common factor keeps the joint SR direction while limiting either block.
    fraction = min(1., .035 / max(length, 1e-15),
                   .020 / max(abs(d[:54]).max(), 1e-15),
                   .100 / max(abs(d[54:]).max(), 1e-15))
    d *= fraction
    if not np.isfinite(d).all():
        raise FloatingPointError("Nonfinite update")
    pos = 0
    for key in FIT:
        arr = params[key]
        arr += d[pos:pos+arr.size].reshape(arr.shape)
        pos += arr.size
    assert pos == len(d)
    return dict(sr_length=float(length*fraction), step_fraction=float(fraction))


def train():
    state = reference()
    rng = np.random.default_rng(641037)
    chains, samples = 24, 160
    x = rng.random((chains, base.N, 2))
    step, history, tail = .0064, [], []
    start = time.monotonic()
    for i in range(24):
        E, O, acceptance, x, widths = tr.sample(
            rng.integers(1, 2**31-1, chains), x, *state.values(),
            10000 if i == 0 else 500, samples, 20, step, i == 0, True)
        if not np.isfinite(E).all() or not np.isfinite(O).all():
            raise FloatingPointError("Nonfinite batch")
        metrics = update(state, E, O, 100. if i < 16 else 60., .08)
        step = float(widths.mean() * np.exp(.25*(acceptance.mean()-.5)))
        metrics.update(updates=i+1, pre_update_mean=float(E.mean()),
                       acceptance=float(acceptance.mean()), elapsed=time.monotonic()-start)
        history.append(metrics)
        print(json.dumps(metrics), flush=True)
        if i >= 16:
            tail.append({k: state[k].copy() for k in FIT})
    for k in FIT:
        state[k] = np.mean([t[k] for t in tail], axis=0)
    np.savez_compressed("joint.npz", **state)
    # A constant amplitude offset balances the bridge. Use training endpoints
    # only, so neither the candidate nor the offset uses the evaluation chains.
    old = reference()
    offset = np.median([tr.logamp(y, *state.values()) - tr.logamp(y, *old.values()) for y in x])
    report = dict(seed=641037, chains=chains, samples=samples, thin=20, burn=10000,
                  average_updates=list(range(17,25)), offset=float(offset), history=history,
                  sha256=hashlib.sha256(Path("joint.npz").read_bytes()).hexdigest())
    Path("joint_train.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


def check(path):
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as j
    import nodebase as nb
    import neural
    import state_backflow
    state = load(path)
    old = reference()
    for key in ORDER[:3]:
        np.testing.assert_array_equal(state[key], old[key])
    apply = state_backflow.build(json.loads(Path("../instance.json").read_text()))
    grad = jax.jit(jax.grad(lambda p, x: apply(p, x)[1][0]))
    peak = 0.
    for x in np.random.default_rng(715632).random((3,26,2)):
        ref = grad({k:j.asarray(v) for k,v in state.items()}, j.asarray(x.reshape(1,52)*base.L))
        deriv = np.concatenate([np.asarray(ref[k]).ravel() for k in FIT])
        e, o = tr.energy_obs(x, *state.values(), True)
        np.testing.assert_allclose(o, deriv, atol=1e-7, rtol=1e-9)
        peak = max(peak, np.max(abs(o-deriv)))
        u,c,p,w,bb,a,bc = state.values()
        expected = nb.logpsi(x,u,c,p,bc)[1]+neural.correction(x,w,bb,a)
        np.testing.assert_allclose(tr.logamp(x,*state.values()), expected, rtol=0,atol=1e-10)
    print(json.dumps(dict(columns=len(o), max_gradient_error=peak, state=str(path))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check")
    args = parser.parse_args()
    if args.check:
        check(args.check)
    else:
        train()
