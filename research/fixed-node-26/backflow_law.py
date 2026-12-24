"""Do the zeros follow the state's own force?  Backflow against force, wave by wave, and a formula for the ratio.

    python backflow_law.py state.npz [chains draws]        env NE, NU, RS

The backflow moves electron i by grad_i sum_j Y(r_ij); the force of the pair function is grad_i sum_j u(r_ij).  Both are split into their waves k and into a
density and a spin part (sum and difference over the two spin pairs).  lambda_k = Y_k / u_k in units of 1 / sqrt(2 rs) is printed for the fitted state and
for the formula

    lambda_k = 2 kappa <(k.p)^2 / (omega_k + e(p + k) - e(p))> / <(k.p)^2>,        kappa = 1 / (2 rs^2),

averaged over filled p with p + k empty: how long a push by the wave k lasts for a pair (p, p + k).  omega_k is the plasma oscillation joined to the pair
energies for the density, kappa k^2 / S0 for the spin, S0 the structure factor of the filled shells.  No number is fitted.

With chains and draws the energies of three states with the same positive factor are sampled: fitted zeros, zeros by formula, plane waves.
"""

import sys

import numpy as np

import fn
import jstate as js
import newton as nw

C, N, RS, L, k = nw.C, nw.N, nw.RS, nw.C.L, nw.C.k
UP, DOWN = fn.U, fn.N - fn.U
GRID = 192
axis = np.arange(GRID) * L / GRID
X, Y = np.meshgrid(axis, axis, indexing="ij")
waves = np.fft.fftfreq(GRID, 1 / GRID).astype(int)
bend = lambda z: (1 - np.cos(k * z)) * (1 + (1 - np.cos(k * z)) / 6 + 2 * (1 - np.cos(k * z)) ** 2 / 45)
TAU = (bend(X) + bend(Y)) / k**2  # periodic r^2 / 2
fourier = lambda a: np.real(np.fft.fft2(a)) * (L / GRID) ** 2
back = lambda a: np.real(np.fft.ifft2(a)) / (L / GRID) ** 2


def shells(p):
    """coefficients of the shells of waves on the grid of wave vectors"""
    out = np.zeros((GRID, GRID))
    for (a, b), s in zip(np.asarray(C.sh), np.asarray(C.shi)):
        for sign in (1, -1):
            out[sign * a % GRID, sign * b % GRID] = p[s] * L * L
    return out


def split(f):
    """density and spin part of a function given for like and unlike spins"""
    like, unlike = (fourier(f(s)) for s in (0, 1))
    return ((like + unlike) / 2, (like - unlike) / 2) if DOWN else (like, 0 * like)


def force(P):
    r, q = np.sqrt(2 * TAU), 2 * TAU / js.RW**2

    def u(s):
        contact = RS * (1 if s else 1 / 3) * r * np.exp(-2 * TAU)
        smooth = sum(P["u"][j, s] * np.exp(-TAU / w**2) for j, w in enumerate(js.PW))
        return contact + smooth + np.polynomial.polynomial.polyval(q, js.LAGUERRE @ P["ur"][:, s]) * np.exp(-q / 2)

    density, spin = split(u)
    return density + shells(P["p"]), spin + shells(P["ps"])


def displacement(P):
    density, spin = split(lambda s: -sum(P["h"][j, s] * w**2 * np.exp(-TAU / w**2) for j, w in enumerate(js.PW)))
    for i, j in ((0, 1), (1, 0), (0, -1), (-1, 0)):  # the long-wave flow
        density[i, j] -= L * L / 2 * (P["flow"][1] + (0 if DOWN else P["flow"][0]))
        spin[i, j] -= L * L / 2 * (P["flow"][0] if DOWN else 0)
    return density, spin


def law(largest=12):
    """lambda_k by the formula for all waves of the grid: density and spin"""
    square = [(a, b) for a in range(-9, 10) for b in range(-9, 10)]
    filled = np.array(sorted(square, key=lambda q: q[0] ** 2 + q[1] ** 2)[:UP])
    inside = set(map(tuple, filled))
    kappa = 0.5 / RS**2
    out = np.zeros((2, GRID, GRID))
    for i, a in enumerate(waves):
        for j, b in enumerate(waves):
            if max(abs(a), abs(b)) > largest or not (a or b):
                continue
            free = np.array([tuple(q) not in inside for q in filled + (a, b)])
            e = k * k * (a * a + b * b)
            kp = k * k * (filled[free] @ (a, b))
            plasma = 2 * np.sqrt(e) / RS**3
            density = np.sqrt((kappa * e / free.mean()) ** 2 + plasma)
            weight = kp**2 + 1e-9
            for c, omega in enumerate((density, kappa * e / free.mean())):
                out[c, i, j] = 2 * kappa * (weight / (omega + kappa * (e + 2 * kp))).sum() / weight.sum()
    return out


def table(P, highest=3.3):
    (u, us), (y, ys), lam = force(P), displacement(P), law()
    unit = 1 / np.sqrt(2 * RS)
    seen = set()
    print("     k   density: fitted formula ratio   spin: fitted formula ratio")
    for a, b in sorted(((a, b) for a in range(9) for b in range(a + 1) if a), key=lambda q: q[0] ** 2 + q[1] ** 2):
        q = k * np.hypot(a, b)
        if a * a + b * b in seen or q > highest:
            continue
        seen.add(a * a + b * b)
        row = [y[a, b] / u[a, b] / unit, lam[0, a, b] / unit]
        row += [ys[a, b] / us[a, b] / unit, lam[1, a, b] / unit] if DOWN else [0, 1]
        print("%6.2f %15.2f %7.2f %5.2f %14.2f %7.2f %5.2f" % (q, *row[:2], row[0] / row[1], *row[2:], row[2] / row[3]))


def by_formula(P):
    """the state with the backflow of the formula, written in the state's own seven Gaussians and long-wave flow"""
    lam, u = law(), force(P)
    density, spin = lam[0] * u[0], lam[1] * u[1]
    step = L / GRID
    slope = lambda a, i: (np.roll(a, -1, i) - np.roll(a, 1, i)) / (2 * step)
    side = lambda z: np.sin(k * z) * (1 + (1 - np.cos(k * z)) / 3 + 2 * (1 - np.cos(k * z)) ** 2 / 15) / k
    weight = np.sqrt(1 - np.exp(-((2 * TAU) ** 2) / 1.3**4)).ravel()  # few pairs come closer than 0.8
    column = lambda a, b: np.r_[weight * a.ravel(), weight * b.ravel()]
    base = [column(np.exp(-TAU / w**2) * side(X), np.exp(-TAU / w**2) * side(Y)) for w in js.PW]
    A = np.stack([*base, column(k * np.sin(k * X), k * np.sin(k * Y))], 1)
    size = np.linalg.norm(A, axis=0)
    fit = []
    for pair in (density + spin, density - spin):
        target = column(slope(back(pair), 0), slope(back(pair), 1))
        M = (A / size).T @ (A / size) + 1e-6 * np.eye(8)
        fit.append(np.linalg.solve(M, (A / size).T @ target) / size)
    like, unlike = fit if DOWN else (fit[0], 0 * fit[0])
    flow = [(like[7] - unlike[7]) / 2, (like[7] + unlike[7]) / 2] if DOWN else [like[7], 0]
    return {**P, "h": np.stack([like[:7], unlike[:7]], 1), "flow": np.array(flow)}


def main():
    P, _, _, _, x = nw.load(sys.argv[1])
    print("N %d rs %g, lambda in units of 1 / sqrt(2 rs)" % (N, RS))
    table(P)
    if len(sys.argv) < 4:
        return
    chains, draws = map(int, sys.argv[2:4])
    x = x[np.random.default_rng(3).choice(len(x), chains, replace=chains > len(x))]
    still = {**P, "h": 0 * P["h"], "flow": 0 * P["flow"]}
    for name, state in (("fitted zeros", P), ("zeros by formula", by_formula(P)), ("no backflow", still)):
        _, o, _ = nw.sample(state, None, None, 0, x, 11, 60, draws)
        print("%-18s %.1f +- %.1f" % (name, *fn.mean_se(o.reshape(chains, draws, -1)[..., 4])), flush=True)


if __name__ == "__main__":
    main()
