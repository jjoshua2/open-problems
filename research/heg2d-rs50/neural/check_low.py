# SPDX-License-Identifier: Apache-2.0
"""Check that modified checkpoints reproduce the reweighted energies."""
import json
import numpy as np
from fit_modes import OUT, SPLITS, digest
from low_shells import TEST, ARMS
import learned


def check():
    errors = []
    for b, seeds in TEST.items():
        assert set(seeds).isdisjoint(SPLITS[b])
        fit = json.loads((OUT/f"lowfit_{b}.json").read_text())
        old = tuple(learned.load(f"grouped-results/box_{b}.npz").values())
        for name in ARMS:
            path = OUT/f"low_{name}_{b}.npz"
            assert digest(path) == fit["models"][name]["sha256"]
            new = tuple(learned.load(str(path)).values())
            for seed in seeds:
                with np.load(OUT/f"samples_{seed}.npz") as z:
                    x = z["positions"][1, 37].reshape(26, 2)
                with np.load(OUT/f"lowtest_{seed}.npz") as z:
                    lr, de, _ = z[name][1, 37]
                    e = z["base"][1, 37]
                s0, l0 = learned.wave(x, old)
                s1, l1 = learned.wave(x, new)
                assert s0 == s1
                direct = learned.observables(x, new)[0]
                errors.append([abs(2*(l1-l0)-lr), abs(direct-e-de)])
    worst = np.max(errors, axis=0)
    assert worst[0] < 1e-9 and worst[1] < 1e-10
    print("Configurations checked", len(errors), "max log-weight and energy errors", worst)


if __name__ == "__main__":
    check()
