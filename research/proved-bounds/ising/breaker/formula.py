"""The open-cell formula against own exact energies of open 4x4, 4x5, 4x6 and 5x5 cells, with the certificate behind e.   python3 formula.py h ...

E(L1 x L2) >= C(4,4) + (L2 - 4) s(4) + (L1 - 4) [s(4) + (L2 - 4) e], floors of C, s and e as in the author's table."""
import sys, time
from fractions import Fraction as F
import ed, recompute

s, e, c = recompute.author()
for h in sys.argv[1:]:
    C = c[4, 4][F(h)]
    strip = recompute.best([s[4, 6], s.get((4, 4), {})], F(h))
    inf = recompute.best(list(e.values()), F(h))
    for L1, L2 in ((4, 4), (4, 5), (4, 6), (5, 5)):
        t = time.time()
        E = ed.ground(L1, L2, 0, 0, float(h), floor=False, vector=False)[0]["E"]
        low = float(C + (L2 - 4) * strip + (L1 - 4) * (strip + (L2 - 4) * inf))
        print(f"h {h} open {L1}x{L2}: exact {E:.7f}  formula {low:.7f}  slack {E - low:+.7f}  per site {(E - low) / L1 / L2:.6f}  {'ok' if low <= E else 'VIOLATED'}  {time.time() - t:.0f}s", flush=True)
