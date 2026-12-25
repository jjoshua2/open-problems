"""The final formula against exact energies of small cells: E(LxM) >= E(2x2) + (L-2 + M-2) s(2) + (L-2)(M-2) e with exact lower values
s(2) >= ring of 10 columns / 10 and e >= 4x4 torus / 16 (4x6 torus / 24 where stored); and the diagonal bonds alone. python3 formula.py"""
from ed import energy, ground, cell, E
for J2 in (0.0, 0.3, 0.5):
    c, s = energy(2, 2, J2, False, False), energy(2, 10, J2, False, True) / 10
    k = f"4x6 J2={J2} col=ring row=ring"
    e = E[k] / 24 if k in E else E[f"4x4 J2={J2} col=ring row=ring"] / 16
    for L, M in ((4, 4), (4, 5), (2, 8), (3, 6), (3, 7), (5, 4)):
        if (L % 2 == 0 or L >= 2) and f"{L}x{M} J2={J2} col=open row=open" in E:
            x = E[f"{L}x{M} J2={J2} col=open row=open"]
            print(f"J2={J2} {L}x{M}: exact {x:.6f}, formula {c + (L - 2 + M - 2) * s + (L - 2) * (M - 2) * e:.6f}, slack {x - c - (L - 2 + M - 2) * s - (L - 2) * (M - 2) * e:+.6f}")
for L, M in ((4, 4), (4, 5), (3, 6)):
    d = [(a, b, 1.0) for a, b, J in cell(L, M, 2.0, False, False) if J == 2.0]
    print(f"diagonal bonds alone on open {L}x{M}: {ground(L * M, d) / (L * M):.6f} per site, plain lattice -0.669437")
