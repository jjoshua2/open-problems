"""Do chains that start squeezed together come back?  A state with a false maximum of |psi| at high density would trap them.

python compressed.py weights.npz [chains per factor]        env NE, NU, RS
"""

import sys

import numpy as np

import fn
import newton as nw

FACTORS = (0.2, 0.4, 0.6, 0.85)

if __name__ == "__main__":
    Pt, Pr, D, T0, x = nw.load(sys.argv[1])
    each = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    rng = np.random.default_rng(1)
    base = x[rng.choice(len(x), len(FACTORS) * each)]
    x0 = base * np.repeat(FACTORS, each)[:, None]
    normal, energy = nw.energy(Pt, Pr, D, T0, base)
    first, _ = nw.energy(Pt, Pr, D, T0, x0)
    print("log|psi| of usual positions %.1f +- %.1f, energy %.0f" % (normal.mean(), normal.std(), np.median(energy)))
    end = x0
    for turn in range(4):
        end = nw.sample(Pt, Pr, D, T0, end, 5 + turn, 60, 1)[0][:, -1]
    last, energy = nw.energy(Pt, Pr, D, T0, end)
    for k, f in enumerate(FACTORS):
        i = slice(k * each, (k + 1) * each)
        low = (last[i] < normal.min() - 20).sum()
        print(
            "squeezed to %.2f: log|psi| %.0f (highest %.0f) at the start, %.1f +- %.1f at the end, energy %.0f, chains left behind %d of %d"
            % (f, np.median(first[i]), first[i].max(), last[i].mean(), last[i].std(), np.median(energy[i]), low, each)
        )
