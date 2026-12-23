"""Run the reference C++ sampler (spinsector/wide.h at 3deb470) for the frozen 114-electron states.

The sampler draws from psi^2 (c + K |grad log psi|^2), so both kinetic estimators have finite variance after
reweighting by w = 1 / (c + K |grad log psi|^2). Energies are in uHa per electron and positions in units of rs.
Columns of a sample: log|psi|, sign, local kinetic, gradient kinetic, potential, local energy, acceptance, x.
"""
import ctypes as ct, json, os
from pathlib import Path
import numpy as np

REF = Path(os.environ["WORK"]) / "ref/research/heg-periodic-fields"      # WORK is the folder given to prepare.sh
N, D, RS = 114, 2, 30.0
K = 5e5 / N / RS**2
I, F, V = ct.c_int, ct.c_double, ct.c_void_p


def load():
    lib = ct.CDLL(str(REF / "spinsector/widesquare.so"))
    lib.sample.argtypes = [I, I, I, F, V, I, I, I, I, I, F, V, V, V, V]
    lib.sample.restype = None
    p = np.array(json.loads((REF / "spinsector/data/freshslopeS114.json").read_text())["p"])
    g = json.loads((REF / "lowq/data/slopeS114.json").read_text())
    return lib, np.ascontiguousarray(np.r_[p, g["c"], g["mu"]]), g["c"]


def evaluate(lib, p, x):
    """log|psi|, laplacian of log psi, sign, gradient (rs units)."""
    x = np.ascontiguousarray(x.reshape(-1, N * D), float)
    y = np.empty((len(x), N * D + 6))
    lib.sample(D, N, N // 2, RS, p.ctypes.data, 0, len(x), 0, 0, 0, 0.0, x.ctypes.data, y.ctypes.data, None, None)
    return y[:, np.r_[0, 2, 1, 6:y.shape[1]]]


def draw(lib, p, seed, chains, saves, burn, thin):
    step = 0.21 * (14 / N) ** 0.15
    y = np.empty((chains, saves, 7 + N * D))
    lib.sample(D, N, N // 2, RS, p.ctypes.data, seed, chains, burn, saves, thin, step, None, y.ctypes.data, None, None)
    y[:, :, 2:4] *= np.array([-1, 1]) * K
    y[:, :, 2] -= y[:, :, 3]
    assert np.isfinite(y).all()
    return y


def jack(num, den):
    """Ratio of chain sums with a leave-one-chain-out error. num and den: (chains, saves)."""
    a, b = num.sum(1), den.sum(1)
    full = a.sum() / b.sum()
    j = (a.sum() - a) / (b.sum() - b)
    m = len(a)
    return float(full), float(np.sqrt((m - 1) / m * ((j - j.mean()) ** 2).sum()))
