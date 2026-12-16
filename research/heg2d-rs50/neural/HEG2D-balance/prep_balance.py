# SPDX-License-Identifier: Apache-2.0
"""Recover the common compact preimages and compact/target log weights."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import prepare_flow as prep
import cache_coupled as cache
import push_coupled as old
import push_order as compact
import time
import sys

root = Path('balance')
keys = ('x','u','v','e','w','log')

def raw(s):
    return root/f'{s}.npz'

def build(s):
    prep.folder = cache.root = old.here = compact.folder = root
    prep.newseeds = cache.test = old.confirm = [s]
    prep.raw = raw
    prep.prepare(s)
    jobs = [(s, i) for i in range(0, 9600, 1200)]
    for tag, fn in [('base', cache.part), ('phys', compact.job)]:
        if tag == 'phys':
            old.run([s])
        with ProcessPoolExecutor(4) as pool:
            row = dict(zip(keys, map(np.concatenate, zip(*pool.map(fn, jobs)))))
            np.savez(root/f'{tag}{s}.npz', **row)
    # This is the compact/target ratio. Check it after reconstructing Coulomb 5.
    assert np.isfinite(row['log']).all()
    print(s, np.max(abs(row['log'])), row['e'].mean(), row['e'].std(), flush=True)

if __name__ == '__main__':
    for seed in map(int, sys.argv[1:]):
        while not raw(seed).exists():
            time.sleep(2)
        time.sleep(1)
        build(seed)
