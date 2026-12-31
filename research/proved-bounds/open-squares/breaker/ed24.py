"""24-site tori, cylinders and strips for the ring part of the argument: python3 ed24.py (about 90 s per cell on a busy core)"""
from ed import energy
six = {0.0: -0.678872, 0.3: -0.562459, 0.5: -0.503810}        # published 6 x 6 tori, per site
for J2 in (0.5, 0.0, 0.3):
    t44, t46 = energy(4, 4, J2, True, True) / 16, energy(4, 6, J2, True, True) / 24
    print(f"J2={J2}: torus 4x4 {t44:.6f} <= 4x6 {t46:.6f} <= 6x6 {six[J2]}", flush=True)
    g4 = {P: energy(4, P, J2, True, True) for P in (4, 6)}
    if J2 == 0.5:
        c4, c6 = {M: energy(4, M, J2, True, False) for M in (2, 3, 4, 6)}, {M: energy(6, M, J2, True, False) for M in (2, 4)}
        print(f"J2={J2}, column = ring of 4: f(4) - [f(2)+f(6)]/2 = {c4[4] - (c4[2] + c4[6]) / 2:+.6f}, f(6)/6 - g(6)/6 = {(c4[6] - g4[6]) / 6:+.6f}")
        print(f"J2={J2}, column = ring of 6: f(4) - f(2) - g(4)/2 = {c6[4] - c6[2] - g4[6] / 2:+.6f}, f(4)/4 - g(4)/4 = {(c6[4] - g4[6]) / 4:+.6f}", flush=True)
        f = {M: energy(4, M, J2, False, False) for M in (2, 3, 4, 5, 6)}
        g = {P: energy(4, P, J2, False, True) for P in (4, 6)}
        print(f"J2={J2}, open column of 4: f(4) - [f(2)+f(6)]/2 = {f[4] - (f[2] + f[6]) / 2:+.6f}, g(4)/16 {g[4] / 16:.6f} <= g(6)/24 {g[6] / 24:.6f} <= f(6)/24 {f[6] / 24:.6f};"
              f" f(M) - f(2) - (M-2) g(6)/6: {[round(f[M] - f[2] - (M - 2) * g[6] / 6, 5) for M in f]}", flush=True)
