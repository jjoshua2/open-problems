"""Tests the column inequalities of REPORT.md (method 1) with exact energies of small cells.

    python3 check_columns.py
"""
from exact import bonds, energy

for W, longest in ((2, 8), (4, 5)):
    for J2 in (0.0, 0.2, 0.5, 0.8):
        f = {M: energy(W * M, bonds(W, M, J2)) for M in range(1, longest + 1) if W * M > 2}
        g = {P: energy(W * P, bonds(W, P, J2, True, False)) for P in range(4, longest + 1, 2)}
        gaps = {f"open {a}+{b}": f[a + b] - (f[2 * a] + f[2 * b]) / 2
                for a in range(1, longest) for b in range(a + 1, longest) if 2 * b <= longest and 2 * a in f}
        gaps.update({f"open {P} from {P // 2} and ring": f[P] - f[P // 2] - g[P] / 2 for P in g if P % 4 == 0})
        gaps.update({"rings 4, 6, 8": g[6] - (g[4] + g[8]) / 2} if 8 in g else {})
        low = min(gaps.values())
        print(f"width {W}, J2 = {J2}: smallest gap {low:.6f} in", min(gaps, key=gaps.get), "of", len(gaps), "inequalities", flush=True)
        assert low >= -1e-9 or J2 > 0.5
