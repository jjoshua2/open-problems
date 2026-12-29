"""Rebuild the untreated control without relying on an unavailable 113 checkpoint.

Run from a fresh copy of the pinned qmbl-gas-rounds, with the QMBL data
directory as argument. The trainer's single-precision energy is not used.
"""
import hashlib
from pathlib import Path
import subprocess
import sys

import numpy as np

data = Path(sys.argv[1]).resolve() / 'HEG2D'
name = 'square_69_P_69_0_75'
source = Path('states/HEG2D') / name / 'params.npz'
carry = Path('train/carry.py')
for path, expected in [
    (source, 'bdf84e27d6f1b9024bc575b363e6a5c4b378489bf0597902c1643a999156ee90'),
    (carry, '455a60fa7ab33df49362d9c4ee72e224faf14d7c6a629d98a6d8a66a205832c4'),
    (Path('state.py'), '8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c'),
    (Path('train/engine.cpp'), '57404927ac5b1069b03dfb137055e7acaf0c970402225fb654f106019b396d9f'),
]:
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(str(path))
with np.load(source, allow_pickle=False) as p:
    np.savez('src.npz', instance=(data / (name+'.json')).read_text(),
             **{'p_'+k:p[k] for k in p})
# The archive normally repairs before fitting to the larger cell. This
# experiment isolates the effect of a single coefficient *after* the refit.
old = "no_cliff(p0[f'u{q}'])"
text = carry.read_text()
assert text.count(old) == 1
control = Path('train/carry_raw.py')
with control.open('x') as out:
    out.write(text.replace(old,"p0[f'u{q}']"))
subprocess.run([sys.executable, str(control), 'src.npz', str(data/'square_113_P_113_0_75.json'),
                'raw.npz', '--walkers', '48', '--moves', '80'], check=True, stdout=subprocess.DEVNULL)
with np.load('raw.npz',allow_pickle=False) as s:
    print('Untreated u2', s['p_u2'][0,:3])
