"""Outside numbers against the statements (benchmark metadata, quoted): exact 4x4 open cells, exact 6x6 torus at h = 3, chains, 12 x 12 open cells."""
from fractions import Fraction as F
import json
import numpy as np
import recompute

A = recompute.author()
mine = {(r["W"], r["P"], r["ringW"], r["ringP"], r["h"]): r["rayleigh"] for r in map(json.loads, open("/tmp/ising_ref/mine/ed24.json"))}
print("open 4x4, benchmark exact - mine:", {h: float(f"{v - mine[4, 4, 0, 0, h]:.1e}") for h, v in
      (("1", -26.8605046395279), ("2", -35.90725762040889), ("3", -50.18662388277774), ("3.5", -57.824369776403735)) if (4, 4, 0, 0, h) in mine})
six = -115.23270730371848 / 36
print(f"h = 3: torus 4x4 {mine[4, 4, 1, 1, '3'] / 16:.7f} <= 6x6 (benchmark, exact) {six:.7f}; floor of the 8x8 certificate {-3.20233672} below the 6x6 value by {six + 3.20233672:.7f}")
def ring(n, h):                       # free fermions, even sector, periodic chain
    k = (2 * np.arange(n) + 1) * np.pi / n
    return -np.sqrt(1 + h * h + 2 * h * np.cos(k)).sum()
inf = lambda h: -np.sqrt(1 + h * h + 2 * h * np.cos((np.arange(200000) + .5) * np.pi / 200000)).mean()
for h in (0.5, 1.0, 2.0):
    v = [ring(n, h) / n for n in range(4, 41, 2)]
    print(f"chain h {h}: E(P)/P grows with P = 4..40:", bool((np.diff(v) >= -1e-12).all()), f" P=4 {v[0]:.6f} P=40 {v[-1]:.6f} infinite {inf(h):.6f}")
for h, e in (("2.5", -395.66232), ("3", -457.041866), ("3.5", -524.5171056), ("4", -593.53892352)):
    v = float(recompute.floor(A, 12, "O", F(h)))
    print(f"open 12x12 h {h}: formula {v:.6f}  best energy (VMC) {e / 144:.6f}  gap {100 * (e / 144 - v) / abs(e / 144):.3f}%", "ok" if v < e / 144 else "VIOLATED")
