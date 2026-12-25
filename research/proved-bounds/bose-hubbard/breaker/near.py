"""The identity and the payments on realistic states: every 2 x 2 plaquette in its own ground state (4 bosons, open edges, all occupations),
or every site in the best uncorrelated state with one boson on average. Positive amplitudes, density 1, so energy >= floor must hold and the
rest of the certificate must be at least minus the amount paid for it.

    python3 near.py L16_U16.8 ...
"""
import itertools, sys
import numpy as np
import own, states
D = own.D


def plaquette(L, U):
    basis = [o for o in itertools.product(range(5), repeat=4) if sum(o) == 4]
    at = {o: i for i, o in enumerate(basis)}
    H = np.diag([U / 2 * sum(n * (n - 1) for n in o) for o in basis])
    for o in basis:
        for i, j in ((0, 1), (2, 3), (0, 2), (1, 3)):            # sites 0..3 = (0,0), (0,1), (1,0), (1,1)
            for p, q in ((i, j), (j, i)):
                if o[q]:
                    new = list(o); new[p] += 1; new[q] -= 1
                    H[at[tuple(new)], at[o]] -= np.sqrt(o[q] * (o[p] + 1))
    v = abs(np.linalg.eigh(H)[1][:, 0])
    full = np.zeros((D,) * 4)
    for o, a in zip(basis, v): full[o] = a
    return states.State(L, (2, 2), [full], np.zeros((L // 2, L // 2), dtype=int))


def uncorrelated(L, U):
    best = None
    n = np.arange(D)
    for x in np.linspace(0.02, 0.6, 59):
        for w in np.linspace(0, 0.3, 31):
            v = np.zeros((1, D)); v[0, :5] = [x, 1, x, x * w, x * w * w]
            v = states.tuned(v, 1.0)[0]
            e = -4 * (np.sqrt(n[1:]) @ (v[1:] * v[:-1])) ** 2 + U / 2 * (v ** 2 @ (n * (n - 1)))
            if best is None or e < best[0]: best = e, v
    return states.State(L, (1, 1), [best[1]], np.zeros((L, L), dtype=int))


for cell in sys.argv[1:]:
    code, rest, size, d, info, ops, _ = own.rest_of(cell)
    names = [own.decode(c) for c in code]
    single = [names.index([(0, 0, q)]) for q in ("E22", "E33", "R")]
    price = np.array([own.price(c) for c in code])
    r = rest.astype(float)
    need = np.array([0.0] * 4)
    for m in np.nonzero(r < 0)[0]:
        if m and m not in single: need += -r[m] * price[m]
    spare = r[single]
    paid = need[3] + np.maximum(need[:3] - spare, 0).sum()
    print(f"{cell}: needed per <E22>, <E33>, <R>, 1: {need}, spare {spare}, paid {paid:.3e}, floor {r[0]-paid:.7f}, negative coefficients {(r[1:]<0).sum()}, "
          f"sum of their sizes {-r[1:][r[1:]<0].sum():.3e}", flush=True)
    for what, S in (("plaquettes in their ground state", plaquette(info["L"], info["U"])), ("best uncorrelated state", uncorrelated(info["L"], info["U"]))):
        off, e, n, parts, y = states.sides(cell, S, code, rest, log=lambda *a, **k: None)
        room = price @ np.append(y[single], 1) - y
        print(f"   {what}: density {n:.6f}, energy {e:.6f} >= floor {r[0]-paid:.6f}; identity off by {off:.1e}; rest {r[1:]@y[1:]:+.3e} >= {-paid:.3e}; "
              f"moments {y.min():.1e} to {y.max():.3f}, least margin of the prices {room[1:].min():.1e}", flush=True)
        assert abs(off) < 1e-11 and e > r[0] - paid and r[1:] @ y[1:] >= -paid and y.min() > -1e-13 and room[1:].min() > -1e-12
