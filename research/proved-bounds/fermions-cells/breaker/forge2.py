"""1. A cell certificate whose q['density'] is not N / V: cells.py corrects it with lam[0], which need not belong to the density row.  2. Boxes of ALL closed X of n7_U8."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/work")
import numpy as np, cellproof, proof
d = dict(np.load(HERE + "/../certificates/P4x4_7_8.npz")); q = json.loads(str(d["q"])); path = HERE + "/work/forged.npz"
for dens in (0.875, 0.8438):
    q["density"] = dens; d["q"] = json.dumps(q); np.savez(path, **d)
    C = proof.Certificate(*cellproof.load(path))
    lost = 1.001 * sum(c * max(C.lift(i, tuple(k)) for k in b.k) for i, (b, c) in enumerate(zip(C.P.blocks, C.cost)))
    print(f"P4x4 with density {dens}: value {C.value:.9f}; accepted for 7+7: {round(dens * 16) == 14}; floor of cells.py {C.value + C.lam[0] * (0.875 - dens) - lost:.9f} (rows[0] = {C.P.rows[0]})", flush=True)
from dump import *
from collections import Counter
for f in ("n7_U8", "n7_U8_tm02"):
    z = np.load(HERE + f"/../certificates/{f}.npz"); q = json.loads(str(z["q"])); P = relax_patched.build(q, log=lambda *a, **k: None, rows=z["rows"])
    nm = P.words.names(); print(f, "boxes of X and one bond, all closed conditions:", Counter(max(box(product(nm[x]), NEAR), box(product(nm[x]), DIAG) if q["tp"] else 0) for x in P.X))
