"""an unpaired cbf state as a paired one: conv.py in.npz out.npz"""
import sys, numpy as np, cbf, ppf, hubbf as H
b, d = cbf.load(sys.argv[1]); s = ppf.State(b, ppf.slater(b.Phi)); s.save(sys.argv[2], x=d["x"]); s, _ = ppf.load(sys.argv[2])
x = np.ascontiguousarray(d["x"][:16], np.int8).copy(); a = b.evaluate(x); c = s.evaluate(x); print("local energies", abs(a[0] - c[0]).max(), "log psi, spread", np.ptp(a[1] - c[1]), "signs", np.unique(a[2] * c[2]))
