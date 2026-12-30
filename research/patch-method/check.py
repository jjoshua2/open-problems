"""DMRG against exact diagonalization on small patches"""
import patches as p
for model, g, lx, ly in (('j1j2', 0.5, 4, 4), ('j1j2', 0.0, 4, 2), ('ss', 0.7, 4, 4), ('ss', 0.7, 4, 2)):
    t = p.bonds(model, g, lx, ly)
    print(model, g, lx, ly, len(t), p.exact(t, lx * ly), p.dmrg(t, lx * ly, 200)[2][0])
