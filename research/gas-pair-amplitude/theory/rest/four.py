"""Motion of four and more electrons: what the tree theory (paths.py) adds beyond the pair terms and the three-electron formula, and the energy that it could give.

    four.py rs state.txt params.npz samples.bin [count=6000] [stars=7]        (sc cell, 7 + 7 electrons)

Three changes of a finished state are compared, each for the pair function and the backflow coordinates together: first order of the paths (pairs), second order (three electrons), all the rest."""
import sys, time
import numpy as np, jax, jax.numpy as jnp
from common import state, amplitudes, samples, forecast
from paths import make

jax.config.update("jax_enable_x64", True)
rs, path, npz, dump = float(sys.argv[1]), *sys.argv[2:5]; opt = dict(a.split("=") for a in sys.argv[5:]); M, stars = int(opt.get("count", 6000)), int(opt.get("stars", 7)); N, STEP = 14, 1e-3
P, q, F, Y, shift = amplitudes("sc", 7, 7, rs, path); orders = make(P, F, np.stack([q * q + 2 * shift] * 2), stars, 7, 7, nodes=10, iters=6)       # A: energy per bond, twice the screening shift as the trained backflow has it
r, e_loc, w = samples(dump, N, M); inst = dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=7, N_dn=7, rs=rs)); pr = {k: jnp.asarray(v) for k, v in np.load(npz).items()}; X = jnp.asarray(r * rs)


def along(part, step):
    def extra(x):
        full, o1, o2 = orders(x); t = (o1, o2, (full[0] - o1[0] - o2[0], full[1] - x - o1[1] - o2[1]))[part]; return step * t[0], step * t[1]
    f = state(extra=extra).build(inst, rule=False); s, l = jax.jit(lambda x: f(pr, x))(X); return np.array(s), np.array(l)


t0 = time.time(); O = []
for part, name in enumerate(("pairs", "three electrons", "four electrons and more")):
    (s1, l1), (s2, l2) = along(part, STEP), along(part, -STEP); a, b = s1 * np.exp(l1 - l1.mean()), s2 * np.exp(l2 - l1.mean()); O.append((a - b) / (a + b) / STEP)
    print("%-24s spread of the change of ln psi %.3f   (%.0f s)" % (name, O[-1].std(), time.time() - t0), flush=True)
np.save("four_%g.npy" % rs, np.array(O)); own = [np.ones(M)]                                   # own numbers of the state: density waves of like and unlike spins, six stars
R = P.near[P.star < stars]; st = P.star[P.star < stars]; half = [k for k, v in enumerate(R) if tuple(v) > (0, 0, 0)]; ph = np.exp(1j * r.reshape(M, N, 3) @ (P.b * R[half]).T); up, dn = ph[:, :7].sum(1), ph[:, 7:].sum(1)
for k in range(stars): own += [(abs(up[:, st[half] == k])**2 + abs(dn[:, st[half] == k])**2).sum(1), (up[:, st[half] == k] * dn[:, st[half] == k].conj()).real.sum(1)]
own = np.array(own[1:]).T
for name, o, B, curve in (("three electrons", O[1], [O[0]], 2 * 10.5), ("four electrons and more", O[2], [O[0], O[1]], 3 * 10.5)):
    print("%-24s spread %.3f, left by the own numbers %.3f, gain %.2f +- %.2f e-6 Ha per electron at strength %.2f" % (name, *forecast(o, np.column_stack([own, *B]), e_loc, w, curve / rs**2, N)))
