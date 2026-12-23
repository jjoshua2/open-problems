"""Mean bonds of a saved wide-cell state: strongest pairing on every tetrahedron, and hexagons whose three dimers are all strong.
python3 wide_order.py state.npz..."""
import sys, numpy as np, wide, pair, wrongphase as w
from hexagon_start import PAIRS
for p in sys.argv[1:]:
    z = np.load(p); B = wide.Box(str(z["box"])); c = pair.Cell(B.N, B.b, 1., z["f"].astype(float)); s, a, hr, dg, q = w.samples(c, 60)
    m = {frozenset((int(i), int(j))): v for i, j, v in zip(c.bi, c.bj, q.mean(0))}; print(p, B.N, "sites")
    for name, T in (("one kind", [tuple(range(4 * t, 4 * t + 4)) for t in range(B.N // 4)]), ("other kind", B.tet)):
        P = np.array([[np.mean([m[frozenset((t[i], t[j]))] for i, j in d]) for d in PAIRS] for t in T]); print("  ", name, "strongest pairing", P.min(1).mean().round(3), "range", P.min(1).min().round(3), P.min(1).max().round(3), "others", ((P.sum(1) - P.min(1)) / 2).mean().round(3), "orientations", np.bincount(P.argmin(1), minlength=3))
    H = B.hexagons(); n = [sum(m[d] < -.35 for d in h) for h in H]; print("   hexagons with three strong alternating bonds", sum(k == 3 for k in n), "of", len(H))
