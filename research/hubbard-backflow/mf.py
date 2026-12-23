"""Mean-field stripe orbitals (particle-hole basis) with a few parameters, any torus."""
import numpy as np, hubbf as H
def hmf(lat, p, lam, site0=0.0, both=False):
    """p: t2 (diagonal hop), t3 (2,0 hop), mu, rho1, rho2 (charge harmonics), m1, m3 (spin harmonics, period 2 lam), dx, dy (pairing), dd1 (pairing modulation), my (mean stagger)"""
    L = lat.L; t2, t3, mu, rho1, rho2, m1, m3, dx, dy, dd1 = p; T = np.zeros((L, L)); DD = np.zeros((L, L)); i = np.arange(L); y = lat.y - site0; q = 2 * np.pi / lam
    for d in range(4): np.add.at(T, (i, lat.nn[:, d]), -1.0)
    l8 = H.Lattice(lat.lx, lat.ly, 8)
    for d in range(4, 8): np.add.at(T, (i, l8.nb[:, d]), -t2)
    for d in range(4): np.add.at(T, (i, lat.nn[lat.nn[:, d], d]), -t3)
    for d in range(4):
        amp = (dy if d < 2 else -dx) * np.ones(L); j = lat.nn[:, d]
        ym = y + (0.5 if d == 0 else -0.5 if d == 1 else 0.0); np.add.at(DD, (i, j), amp * (1 + dd1 * np.cos(q * ym)))
    rho = rho1 * np.cos(q * y) + rho2 * np.cos(2 * q * y) - mu; m = (-1.0) ** (lat.x + lat.y) * (m1 * np.sin(q * y / 2) + m3 * np.sin(3 * q * y / 2))
    A = np.zeros((2 * L, 2 * L)); A[:L, :L] = T + np.diag(rho + m); A[L:, L:] = -T - np.diag(rho - m); A[:L, L:] = DD; A[L:, :L] = DD.T
    return A
def orbitals(lat, p, lam, site0=0.0):
    e, v = np.linalg.eigh(hmf(lat, p, lam, site0)); L = lat.L; return v[:, :L], e[L] - e[L - 1], e
