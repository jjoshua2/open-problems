"""Proves the floor of one cell from its certificate, in double precision with every rounding error bounded.

    python3 cellproof.py NAME ...        certificates/NAME.npz (or a path)

Same steps as proof.py. The certificate belongs to one cell with one number of electrons; Z(k) has to be positive on the momenta of that cell only."""
import json
import os
import sys
import time
import relax
import numpy as np
import proof

HERE = os.path.dirname(os.path.abspath(__file__))


def load(path):
    d = np.load(path, allow_pickle=False)
    q = json.loads(str(d["q"]))
    rows, scale = d["rows"], d["scale"]
    assert rows.ndim == 1 and rows.dtype.kind in "iu" and rows[0] >= 0 and (np.diff(rows) > 0).all()
    assert np.isfinite(scale).all() and (scale > 0).all()
    if q.get("side"):
        a, b = [q["side"]] * 2 if isinstance(q["side"], int) else q["side"]
        assert min(a, b) >= 3 and abs(q["density"] * a * b - round(q["density"] * a * b)) < 1e-9
        q["density"] = round(q["density"] * a * b) / (a * b)
    else:
        assert not q.get("numbers")
    P = relax.build(q, log=lambda *a, **k: None, rows=rows)
    P.rescale(scales=np.split(scale, np.cumsum([b.n for b in P.blocks])[:-1]))
    return q, P, np.split(d["z"].astype(float), np.cumsum([len(b.count) for b in P.blocks])[:-1]), d["lam"].astype(float)


def prove(path):
    q, P, z, lam = load(path)
    C = proof.Certificate(q, P, z, lam)
    lost, worst = 0.0, 0.0
    for a, b in enumerate(P.blocks):
        d = max(C.lift(a, tuple(k)) for k in b.k)
        lost += d * C.cost[a]
        worst = max(worst, d)
    return q, P, C.value - 1.001 * lost, C.value, worst


if __name__ == "__main__":
    for name in sys.argv[1:]:
        t = time.time()
        q, P, low, value, worst = prove(name if name.endswith(".npz") else os.path.join(HERE, "certificates", name + ".npz"))
        side = P.blocks[0].side
        print(f"{name}: {side[0]}x{side[1]} U {q['U']} t' {q['tp']} electrons {round(q['density'] * side[0] * side[1])}: E0/V >= {low:.9f} (value {value:.9f}, largest lift {worst:.1e}, "
              f"{P.words.lib.words_count()} moments, {P.B.shape[0]} equalities, {time.time() - t:.0f}s)", flush=True)
