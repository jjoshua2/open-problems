# SPDX-License-Identifier: Apache-2.0
"""Draw independent reference samples directly from the spin-refitted states."""
import sys
from pathlib import Path
import numpy as np
from sample_modes import batch, load, digest

SEEDS = {310052:(975431,975432),685120:(975435,975436)}
HASHES = {310052:"b0137202bfbb459e65ab5896bf7f776dc62fd62625aff002944c85c0a214ca02",
          685120:"356daa70d7476ee0f19cc5d8c5fb0dffc59dd84f9a6e558dde393fa74fb32bc4"}


def run(seed):
    b, = [b for b in SEEDS if seed in SEEDS[b]]
    path = Path(f"mode-results/low_spin_{b}.npz")
    assert digest(path)==HASHES[b]
    state = load(path)
    rng = np.random.default_rng(seed)
    n = 24
    e,o,_,_,rates = batch(rng.integers(1,2**31-1,n),rng.random((n,26,2)),
                          tuple(state.values()),np.full(n,.0064),16000,400,26,True)
    assert np.isfinite(e).all() and np.isfinite(o).all()
    name = f"samples_{seed}.npz"
    np.savez_compressed(name,energy=e,positions=o[...,:52],gradient=o[...,52:],
                        rates=rates,base=b,seed=seed,sha256=HASHES[b])
    print(name,digest(name),rates.mean(axis=0))


if __name__=="__main__":
    run(int(sys.argv[1]))
