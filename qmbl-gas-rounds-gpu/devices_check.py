"""python devices_check.py STATE.npz [walkers]: the same walkers on one and on all devices: energies, gradients, derivatives over the numbers and their products must agree. On a CPU:
XLA_FLAGS=--xla_force_host_platform_device_count=2 python devices_check.py STATE.npz. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

import jax
import numpy as np

from devices import Crowd
from gas import Gas
from helpers import load

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    g, all_ = Gas(inst, p, 'float32', 'float32'), jax.devices()
    N = (int(sys.argv[2]) if len(sys.argv) > 2 else 64 * len(all_)) // len(all_) * len(all_)
    num, x, out = g.numbers(p), np.resize(s['x'], (N, s['x'].shape[1])) / g.rs, []
    for k in (1, len(all_)):
        C = Crowd(g, 32, 16, all_[:k])
        y = C.place(x)
        e, l, o = C.energy(num, y), C._slope(num, y), C.scores(num, y)
        z, lz, ac = C.walk(num, y, 5, float(s['tau']) / g.rs**2, 20)
        out.append({k: np.asarray(v, float) for k, v in dict(energy=e[0], Laplacian=e[3], log=l[0], gradient=l[3], derivatives=o, products=C.gram(o, o), sums=C._sums(num, y)).items()})
        print(f'{k} x {jax.devices()[0].device_kind}: acceptance {ac:.3f}, log|psi| kept by the moves against a fresh one: {np.abs(np.asarray(lz) - np.asarray(C._slope(num, z)[0])).max():.1e}', flush=True)
    a, b = out
    z = np.asarray(z).reshape(len(all_), -1)
    print('largest differences over the largest value:', ', '.join('%s %.1e' % (k, np.abs(a[k] - b[k]).max() / np.abs(a[k]).max()) for k in a), '; every device moves its walkers with its own random numbers:', len({v.tobytes() for v in z}) == len(z))
