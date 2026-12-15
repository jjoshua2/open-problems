# Apache-2.0. Transfer a patunz-style SJB checkpoint (state.py parameters) from cell size L0 to L1.
# The new u is the least-squares fit (with the cusp kept exact) of u_old(r * L0 / L1) * amp; eta is rescaled
# exactly (eta_new(r) = eta_old(r * s)); the plane-wave Jastrow p is kept (its G shells scale with the cell).
import sys, numpy as np
src, out, L0, L1 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
amp = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
s = L0 / L1; z = dict(np.load(src)); N_U = len(z['u_par'])

def u_eval(free, gamma, Lc, r):
    a0 = free[0]; a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
    c = np.concatenate([free[:1], [a1], free[1:]])
    v = sum(c[l] * r ** l for l in range(len(c)))
    return np.where(r < Lc, (r - Lc) ** 3 * v, 0.0)

def u_fit(target_fn, gamma, Lc):
    t = np.linspace(0.0, 1.0, 2001); r = t * Lc
    c3 = Lc ** 3 * (t - 1) ** 3
    cols = [c3 * (1 + 3 * t)] + [c3 * t ** l for l in range(2, N_U + 1)]
    rhs = target_fn(r) + gamma * Lc * (t - 1) ** 3 * t
    w = np.sqrt(t + 1e-3)
    sol = np.linalg.lstsq(np.stack(cols, 1) * w[:, None], rhs * w, rcond=None)[0]
    return np.concatenate([sol[:1], sol[1:] / Lc ** np.arange(2, N_U + 1)])

for k, g in (('u_par', 1 / 3), ('u_anti', 1.0)):
    old = z[k].copy()
    z[k] = u_fit(lambda r: amp * u_eval(old, g, L0 / 2, r * s), g, L1 / 2)
    rr = np.linspace(0, L1 / 2, 6)
    print(k, np.round(amp * u_eval(old, g, L0 / 2, rr * s), 3), np.round(u_eval(z[k], g, L1 / 2, rr), 3))
for k in ('eta_par', 'eta_anti'):
    c = z[k].copy(); z[k] = c * s ** (np.arange(len(c)) + 3)
if 'w' in z: z['w'] = z['w'] * s ** 2     # 0.5 w |F|^2 with F in bohr
np.savez(out, **z)
