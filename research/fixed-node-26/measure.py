"""Energy of a state from my own sampling.

    python measure.py weights.npz seed chains draws [--random] [--gradient] [--out result.json]        env NE, NU, RS, STEP

The energy is the exact local energy of psi' averaged over psi'^2, with second derivatives by central differences along all coordinates.
The samples visit the neighbourhood of the zeros more often than psi'^2 does and carry weights (newton.weights).
--gradient uses E_L of the front + K |grad chi|^2 instead (same mean for a smooth state, twice the spread, much cheaper in large cells).
Chains start from stored positions, or from uniform random ones with --random.  The two forms are compared on part of the samples: a
difference would mean a jump or a kink that the samples miss.  `gate` is the error of finite differences of psi with the step of the verifier's
kinetic_paths check, in hartree for the whole cell: the largest one relative to the kinetic energy (limit 1e-3) and the mean (limit 0.1 of the
error bar + 1e-6).
"""

import argparse
import json
import time

import numpy as np

import cheap
import fn
import newton as nw
import smooth


def gradient_form(state, xs):
    Pt, Pr, D, T0 = state
    q = fn.mover_action(smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), D[2], [nw.form(D, T0)], xs)
    return q[..., 3], q[..., 5]


def gate(state, xs, step=1e-4 * np.pi**0.5):
    """error of -1/2 lap psi / psi from finite differences of psi and its limiting value, in hartree"""
    Pt, Pr, D, T0 = state
    s, par = smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr)
    a, b = (fn.mover_paths(s, par, D[2], [nw.form(D, T0)], xs, h)[..., 1] for h in (step, step / 2))
    d = (a - b) * 4 / 3 * nw.N * 1e-6
    return d, a * nw.N * 1e-6 - d


def main():
    p = argparse.ArgumentParser()
    p.add_argument("weights")
    p.add_argument("seed", type=int)
    p.add_argument("chains", type=int)
    p.add_argument("draws", type=int)
    p.add_argument("--random", action="store_true")
    p.add_argument("--gradient", action="store_true")
    p.add_argument("--out")
    a = p.parse_args()

    *state, x = nw.load(a.weights)
    plain = state[2] is None
    clock = time.time()
    if a.random:
        x = fn.start(a.chains, a.seed)
    else:
        x = x[np.random.default_rng(a.seed).choice(len(x), a.chains, replace=a.chains > len(x))]
    burn, block = 150 if a.random else 30, 32
    logs, energies, weights, difference = [], [], [], []
    for k in range(0, a.draws, block):
        n = min(block, a.draws - k)
        xs, _, acc = nw.sample(*state, x, a.seed + k, burn if k == 0 else 0, n, guided=not plain)
        x = xs[:, -1]
        w = nw.weights(*state, xs)
        log, e = gradient_form(state, xs) if a.gradient and not plain else nw.energy(*state, xs)
        if not plain:
            part = xs[:, :: max(1, n // 4)]
            other = nw.energy(*state, part)[1] if a.gradient else gradient_form(state, part)[1]
            difference.append(((e[:, :: max(1, n // 4)] - other) * (-1 if a.gradient else 1), w[:, :: max(1, n // 4)]))
        logs.append(log)
        energies.append(e)
        weights.append(w)
        e, w = np.concatenate(energies, 1), np.concatenate(weights, 1)
        print("%6d samples: %.2f +- %.2f  [%.0f s]" % (e.size, *fn.weighted(e, w), time.time() - clock), flush=True)

    log = np.concatenate(logs, 1)
    mean, se = fn.weighted(e, w)
    half = a.draws // 2
    r = dict(
        E=round(mean, 2),
        se=round(se, 2),
        sd=round(float(np.sqrt((w * (e - mean) ** 2).sum() / w.sum())), 1),
        robust_sd=round(float(1.4826 * np.median(np.abs(e - np.median(e)))), 1),
        samples=int(e.size),
        chains=a.chains,
        seed=a.seed,
    )
    r |= dict(start="random" if a.random else "stored", form="gradient" if a.gradient else "exact")
    r |= dict(rhat_energy=round(float(fn.rhat(e)), 4), rhat_log=round(float(fn.rhat(log)), 4))
    r |= dict(
        halves=[round(float(fn.weighted(e[:, i], w[:, i])[0]), 1) for i in (slice(None, half), slice(half, None))],
        largest=round(float(e.max())),
    )
    r |= dict(acceptance=[round(float(v), 2) for v in acc], seconds=round(time.time() - clock))
    if difference:
        d, v = (np.concatenate(z, 1) for z in zip(*difference))
        r["exact_minus_gradient_form"] = [round(float(z), 1) for z in fn.weighted(d, v)]
        g, t = gate(state, xs[:, -4:])
        largest = (np.abs(g) / np.maximum(1, np.abs(t))).max()
        r["gate"] = dict(largest=float("%.1e" % largest), mean=float("%.1e" % g.mean()), samples=int(g.size))
    print(json.dumps(r), flush=True)
    if a.out:
        json.dump(r, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
