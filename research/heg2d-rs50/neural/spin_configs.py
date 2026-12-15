# SPDX-License-Identifier: Apache-2.0
"""Reference sign and amplitude from the forward map and the independent CPU evaluator."""
from pathlib import Path
import numpy as np
from spin_map import field, STEP
from modes import L
import learned

path = Path("mode-results/low_spin_685120.npz")
assert learned.digest(path) == "356daa70d7476ee0f19cc5d8c5fb0dffc59dd84f9a6e558dde393fa74fb32bc4"
state = tuple(learned.load(path).values())
y = np.random.default_rng(975411).random((24,26,2))
x = (y+STEP*field(y))%1.
sign,logs = np.asarray([learned.wave(v,state) for v in y]).T
np.savez("configs.npz",x=x.reshape(-1,52)*L,logpsi=logs+1j*np.pi*(sign<0))
