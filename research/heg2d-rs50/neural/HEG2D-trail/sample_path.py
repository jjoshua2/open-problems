# SPDX-License-Identifier: Apache-2.0
"""Fresh compact samples, 24 chains per seed and 1600 warm-up iterations."""
from sample_order import draw, load, OUT
from pathlib import Path
import time
import numpy as np

seeds = [646311, 646312, 646313, 646314]
if __name__ == '__main__':
    start = time.time()
    for s in seeds:
        b = 310052 if s % 2 else 685120
        state = tuple(load(OUT/f'low_spin_{b}.npz').values())
        rng = np.random.default_rng(s)
        a, r = draw(rng.integers(1, 2**31-1, 24), rng.random((24, 26, 2)), state, 400, 1600)
        assert np.isfinite(a).all()
        np.savez_compressed(Path('path')/f'{s}.npz', a=a[:,:,:106], extra=a[:,:,106], rates=r, base=b)
        print(s, r.mean(0), time.time()-start, flush=True)
