"""Energy of a state from my own sampling.

    python measure.py weights.npz seed chains draws [--random] [--gradient] [--out result.json]        env NE, NU, RS, STEP

The energy is the exact local energy of psi' averaged over psi'^2, with second derivatives by central differences along all coordinates.
--gradient uses E_L of the front + K |grad chi|^2 instead (same mean for a smooth state, twice the spread, much cheaper in large cells).
Chains start from stored positions, or from uniform random ones with --random.  The two forms are compared on part of the samples: a
difference would mean a jump or a kink that the samples miss.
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
    logs, energies, difference = [], [], []
    for k in range(0, a.draws, block):
        n = min(block, a.draws - k)
        xs, _, acc = nw.sample(*state, x, a.seed + k, burn if k == 0 else 0, n)
        x = xs[:, -1]
        log, e = gradient_form(state, xs) if a.gradient and not plain else nw.energy(*state, xs)
        if not plain:
            part = xs[:, :: max(1, n // 4)]
            other = nw.energy(*state, part)[1] if a.gradient else gradient_form(state, part)[1]
            difference.append((e[:, :: max(1, n // 4)] - other) * (-1 if a.gradient else 1))
        logs.append(log)
        energies.append(e)
        done = np.concatenate(energies, 1)
        print("%6d samples: %.2f +- %.2f  [%.0f s]" % (done.size, *fn.mean_se(done), time.time() - clock), flush=True)

    e, log = np.concatenate(energies, 1), np.concatenate(logs, 1)
    mean, se = fn.mean_se(e)
    half = a.draws // 2
    r = dict(
        E=round(mean, 2),
        se=round(se, 2),
        sd=round(float(e.std()), 1),
        samples=int(e.size),
        chains=a.chains,
        seed=a.seed,
    )
    r |= dict(start="random" if a.random else "stored", form="gradient" if a.gradient else "exact")
    r |= dict(rhat_energy=round(float(fn.rhat(e)), 4), rhat_log=round(float(fn.rhat(log)), 4))
    r |= dict(
        halves=[round(float(e[:, :half].mean()), 1), round(float(e[:, half:].mean()), 1)], largest=round(float(e.max()))
    )
    r |= dict(acceptance=[round(float(v), 2) for v in acc], seconds=round(time.time() - clock))
    if difference:
        d = np.concatenate(difference, 1)
        r["exact_minus_gradient_form"] = [round(float(v), 1) for v in fn.mean_se(d)]
    print(json.dumps(r), flush=True)
    if a.out:
        json.dump(r, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
