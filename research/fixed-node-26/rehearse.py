"""Rehearsal of a leaderboard measurement: the sampling protocol and the statistics of QMBL's verifier (v1.14.3) with our own engine, which is some
fifty times faster on a CPU than the verifier with the JAX state.

python rehearse.py <verifier checkout> instance.json weights.npz seed [samples] [--out card.json]        env NE, NU, RS

As in the verifier: 128 chains from uniform random positions, Gaussian moves of all electrons, a step tuned to half acceptance during 2,000 moves
of burn-in, N moves between samples, 65,536 samples.  Its own code then grades the chains.  What differs from a real measurement: log psi and the
local energy come from our engine (compared with the entry's own code by export.py), and so do the random numbers.  The checks of the wave function
itself are in gates.py.
"""

import argparse
import json
import sys
import time

import numpy as np

import cheap
import fn
import newton as nw
import smooth


def series(weights, seed, samples, chains=128, burn=2000):
    Pt, Pr, D, T0, _ = nw.load(weights)
    s, par, form = smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), nw.form(D, T0)
    rng = np.random.default_rng(seed)
    walk = lambda x, moves, step: fn.mover_walk(s, par, D[2], form, x, int(rng.integers(2**40)), moves, step)
    x = rng.uniform(size=(chains, 2 * nw.N)) * nw.C.L
    step, clock = 0.3 * np.pi**0.5, time.time()
    burn = max(burn, 20 * nw.N)
    for _ in range(0, burn, 50):
        x, _, acc = walk(x, 50, step)
        step *= np.exp(acc.mean() - 0.5)
    print(f"burn-in {burn} moves, step {step * nw.RS:.3f} bohr, {time.time() - clock:.0f} s", flush=True)
    energy, log, moved = [], [], []
    while len(energy) * chains < samples:
        x, l, acc = walk(x, max(8, nw.N), step)
        energy.append(fn.mover_energy(s, par, D[2], [form], x)[:, 5])
        log.append(l)
        moved.append(acc > 0)
        if len(energy) % 64 == 0:
            e = np.array(energy).T
            print("%6d samples: %.2f +- %.2f  [%.0f s]" % (e.size, *fn.mean_se(e), time.time() - clock), flush=True)
    moved = np.array(moved, float)
    quarters = moved[: len(moved) // 8 * 8].reshape(-1, 8, chains).mean(1).T
    out = dict(e_loc=np.array(energy).T * nw.N * 1e-6, logabs=np.array(log).T, acc=quarters)
    return out | dict(seed=seed, n_burn=burn, wall_s=time.time() - clock)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("verifier")
    p.add_argument("instance")
    p.add_argument("weights")
    p.add_argument("seed", type=int)
    p.add_argument("samples", type=int, nargs="?", default=65536)
    p.add_argument("--out")
    a = p.parse_args()
    sys.path.insert(0, a.verifier)
    from qrec_verify import measure

    protocol = f"our engine with the verifier's protocol: 128 chains, {max(8, nw.N)} moves of all electrons per sample"
    card = measure.scorecard(json.load(open(a.instance)), series(a.weights, a.seed, a.samples), sampler_desc=protocol)
    e, se = (1e6 * card[k + "_per_site"] for k in ("energy", "sigma"))
    print("%d samples: %.2f +- %.2f, %s" % (card["n_samples"], e, se, card["status"]))
    for g in card["gates"]:
        print(" ", g["status"], g["name"], g["detail"])
    if a.out:
        open(a.out, "w").write(measure.to_json(card))


if __name__ == "__main__":
    main()
