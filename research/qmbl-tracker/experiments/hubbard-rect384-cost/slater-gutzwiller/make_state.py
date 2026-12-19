#!/usr/bin/env python3
"""Free-fermion Slater determinant x scalar Gutzwiller for rectangular-8x48 Hubbard (P both axes).

Hopping -t (t=1) nearest-neighbor periodic; fill lowest Nf single-particle levels per spin.
Checkpoint npz: phi (384 x Nf orbital matrix, real), g scalar. At this filling (176/384) the
free Fermi level is near-degenerate; the determinant still carries the correct nodal structure
of the noninteracting ground state.
"""
import numpy as np
import sys

lx, ly, nf = 8, 48, 176
def site(x, y):
    return (x % lx) * ly + (y % ly)

n = lx * ly
h = np.zeros((n, n))
for x in range(lx):
    for y in range(ly):
        i = site(x, y)
        for dx, dy in ((1, 0), (0, 1)):
            j = site(x + dx, y + dy)
            h[i, j] = h[j, i] = -1.0
w, v = np.linalg.eigh(h)
print('single-particle spectrum: lowest', w[0], 'highest', w[-1])
print('filling', nf, 'levels; e_fermi between', w[nf - 1], 'and', w[nf], 'gap', w[nf] - w[nf - 1])
phi = v[:, :nf]
# free energy per site: 2 spins x sum of lowest nf eigenvalues / n
e_free = 2 * w[:nf].sum() / n
print(f'free-fermion energy per site: {e_free:.10f} (U=0 reference; g=0 variational check target)')
g = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
out = sys.argv[2] if len(sys.argv) > 2 else 'sg.npz'
np.savez(out, phi=phi, g=np.array(g), energy_free_per_site=e_free)
print('written', out)
