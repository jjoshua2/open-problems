"""Tables on the straight line in U through two states of one cell: extrap.py a.npz b.npz U out.npz"""
import sys, numpy as np
a, b = (dict(np.load(f)) for f in sys.argv[1:3]); U = float(sys.argv[3]); t = (U - float(a["U"])) / (float(b["U"]) - float(a["U"])); [a.__setitem__(k, a[k] + t * (b[k] - a[k])) for k in ("b", "f0", "fm", "hop", "kap", "ja", "w", "u", "v")]; a["U"] = U; [a.pop(k, 0) for k in ("rng", "v2", "prev", "dF", "coef", "c0", "it")]; np.savez(sys.argv[4], **a); print("weight of the second", t)
