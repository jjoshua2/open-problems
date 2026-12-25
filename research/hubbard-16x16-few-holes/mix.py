"""state between two runs of the same line: mix.py base.npz child.npz share out.npz (child was started from base; share of the child's change)"""
import sys, numpy as np, cells as J
a, b, w, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; ref = J.Ref(8)
ta, ha = J.tail(ref, a); tb, hb = J.tail(ref, b); n = len(ha); d = max(abs(x - y).max() for x, y in zip(ha, hb)); print("shared orbital steps", n, "of", len(hb), "largest difference", d); assert d < 1e-12
ca, cb = J.coefs(a), J.coefs(b); z = np.load(b); la, lb = ca[0], cb[0]
print("size of the coefficients", np.linalg.norm(la), np.linalg.norm(lb), "cosine", la @ lb / np.linalg.norm(la) / np.linalg.norm(lb))
np.savez(out, th=ta + w * (tb - ta), ths=(ta + w * (tb - ta))[None], hist=np.array(list(ha) + [w * h for h in hb[n:]]), cs=(la + w * (lb - la))[None], c0s=np.array([ca[1] + w * (cb[1] - ca[1])]), cells=z["cells"], lam=z["lam"])
