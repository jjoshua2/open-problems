"""Independent checks on the sampling-free Hubbard reference."""
from itertools import combinations
from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "verifier"))
from gutzwiller_reference import bounds
from qrec_verify.hamiltonians import square_bonds


def enumerate_energy(n, a, b, u, g, edges):
    # Full spin-orbital basis, explicit application of c+_j c_i.
    def bits(count):
        return [sum(1 << i for i in s) for s in combinations(range(n), count)]

    def amp(x):
        return math.exp(-g * (x & (x >> n)).bit_count())

    z, energy = [], []
    for up in bits(a):
        for down in bits(b):
            x = up << n | down
            p = amp(x)
            z.append(p*p)
            energy.append(u * (up & down).bit_count() * p*p)
            for i, j, t in edges:
                for src, dst in ((i, j), (j, i)):
                    for offset in (0, n):
                        r, s = 1 << (src+offset), 1 << (dst+offset)
                        if x & r and not x & s:
                            y = x ^ r
                            sign = (-1)**((x & (r-1)).bit_count() + (y & (s-1)).bit_count())
                            energy.append(-t * sign * p * amp(y | s))
    return math.fsum(energy)/(n*math.fsum(z))


class Reference(unittest.TestCase):
    def test_spin_sectors_and_boundary_signs(self):
        for lx, ly, axes, a, b, u, g in [
            (1, 4, "OP", 2, 2, 8, 2.), (1, 6, "OA", 3, 2, -2, -.4),
            (2, 3, "OP", 1, 4, 4, 0.), (2, 4, "OA", 4, 5, 6, 1.2),
            (2, 3, "OO", 0, 4, 4, .6), (1, 4, "OP", 4, 2, 7, 2.),
            (1, 4, "OP", 0, 0, 3, 0.), (1, 4, "OP", 4, 4, 8, 2.),
        ]:
            with self.subTest(lx=lx, ly=ly, axes=axes, a=a, b=b):
                edges = square_bonds(lx, ly, tuple(axes))[0]
                lo, hi = bounds(lx*ly, a, b, u, g, edges)
                self.assertLessEqual(lo, hi)
                self.assertLess(float(hi-lo), 1e-38)
                exact = enumerate_energy(lx*ly, a, b, u, g, edges)
                self.assertAlmostEqual(float(lo), exact, places=12)

    def test_more_precision_encloses_same_result(self):
        bonds = square_bonds(8, 48)[0]
        a, b = bounds(384, 176, 176, 8, 2., bonds, precision=28)
        c, d = bounds(384, 176, 176, 8, 2., bonds)
        self.assertTrue(a <= c <= d <= b)
        self.assertAlmostEqual(float(d), -.19933618390828353, places=15)


if __name__ == "__main__":
    unittest.main()
