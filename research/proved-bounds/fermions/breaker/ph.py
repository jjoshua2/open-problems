"""Particle-hole map, monotonicity in U and concavity in (U, t') on a 4x4 periodic cell, by exact diagonalisation (referee)."""
import sys
sys.path.insert(0, "/tmp/brk_c")
from ed_test import Cell, lowest
c = Cell(4, 4, False)
E = lambda a, b, U, tp=0.0: lowest(c, a, b, tp, U, k=6)[1]
for a, b, U in ((2, 2, 4.0), (1, 2, 8.0) if False else (2, 1, 8.0)):
    print(f"E(-{U}; {a},{b}) = {E(a, b, -U):.9f}   E({U}; {a},{16-b}) - U a = {E(a, 16 - b, U) - U * a:.9f}")
f = {(U, tp): E(2, 2, U, tp) for U in (0.0, 4.0, 8.0) for tp in (-0.5, -0.25, 0.0)}
print("monotone in U:", all(f[0.0, t] <= f[4.0, t] <= f[8.0, t] for t in (-0.5, -0.25, 0.0)))
print("concave: middle minus mean of the ends", f[4.0, -0.25] - (f[0.0, -0.5] + f[8.0, 0.0]) / 2, f[4.0, -0.25] - (f[0.0, 0.0] + f[8.0, -0.5]) / 2, f[8.0, -0.25] - (f[8.0, 0.0] + f[8.0, -0.5]) / 2)
