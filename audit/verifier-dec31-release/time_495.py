"""Timing only on the frozen #495 checkpoint, synthetic seed 495. No score."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from qrec_verify import heg_kernels as hk, heg_spins, research as R


def measure(fn, count):
    fn()
    trials = []
    for _ in range(3):
        t = time.perf_counter()
        result = fn()
        trials.append((time.perf_counter() - t) / count)
        assert all(np.isfinite(a).all() for a in result)
    return trials


def main(instance_path, checkpoint):
    inst = json.loads(Path(instance_path).read_text())
    assert R.fingerprint(inst) == "784c154799e70393fee4529fc438ba8b216a05a0affeb6aa1f55fb5d7ec57093"
    assert R.source_digest() == "3ed2ca8b3f551ffc489cb9070847cacaa5750ce34fb511013160ed021c9bbd15"
    assert hashlib.sha256(Path(checkpoint).read_bytes()).hexdigest() == (
        "5964491511c206bec6b5f15bba0ba6b3231b9ae43b9b49b07c3f47ed781c6c8f")
    kernel, why = hk.automatic(inst, dict(np.load(checkpoint, allow_pickle=False)))
    assert kernel and kernel.name == "capped3d", why
    cell = kernel.cell
    n, chains, steps = cell.n, 128, 50
    rng = np.random.default_rng(495)
    x = (rng.random((chains, n, 3)) @ cell.A).reshape(chains, -1)
    la = kernel.logpsi(x)[1]
    logu = np.log(rng.random((steps, chains)))
    all_draws = rng.standard_normal((steps, chains, 3*n)), logu
    one_draws = rng.integers(n, size=(steps, chains)), rng.standard_normal((steps, chains, 3)), logu
    trials = {}
    trials["all"] = measure(lambda: kernel.moves(x, la, 0.571, all_draws, False), steps)
    trials["one"] = measure(lambda: kernel.moves(x, la, 2., one_draws, True), steps)
    swaps = heg_spins.Swaps(cell, lambda y: kernel.logpsi(y)[1], 495)
    trials["swap"] = measure(lambda: swaps.go(x, la, 16), 16)
    trials["energy"] = measure(lambda: kernel.energy(x), chains)
    output = dict(kernel=kernel.describe(), threads=os.environ["OMP_NUM_THREADS"],
                  affinity=sorted(os.sched_getaffinity(0)), numpy=np.__version__, seconds=trials)
    for name, statistic in (("fastest", min), ("median", np.median)):
        cost = {k: statistic(v) for k, v in trials.items()}
        hours = {}
        for move, burn in (("all", 9650), ("one", 20*n*n)):
            moves = burn + 512*n
            exchanges = heg_spins.warm_up(burn, n, move) + 512*heg_spins.SWAPS
            hours[move] = (moves*cost[move] + exchanges*cost["swap"] + 65536*cost["energy"]) / 3600
        output[name + "_hours"] = hours
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
