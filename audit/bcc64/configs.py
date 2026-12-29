"""Export the 64 positions at the extreme observation's step and the final step."""

import numpy as np
from bank import Engine, I

with np.load("confirm.npz", allow_pickle=False) as f:
    assert int(f["seed"]) == 8064202 and f["rows"].shape == (256, 64, 5)
    x = f["x"][[58, 255]].reshape(128, 192)
    l = f["rows"][[58, 255], :, 1].ravel()
p = dict(np.load("fourth.npz", allow_pickle=False))
a, s, *_ = Engine(I, p, "double").run(p, x)
np.testing.assert_allclose(a, l, rtol=0, atol=1e-8)
assert (abs(s) == 1).all()
np.savez("configs.npz", x=x, logpsi=l + 1j * np.pi * (s < 0))
