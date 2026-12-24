"""Put a fitted response on a longer cell: rcarry.py small.npz big_state.npz out.npz [factor]. The bracket is a sum over the cell, so its constant is reset to keep the mean at one"""
import sys, numpy as np, cbf
a, d = cbf.load(sys.argv[1]); b, z = cbf.load(sys.argv[2]); s = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0; m = b.geo.L / a.geo.L; assert a.geo.lam == b.geo.lam; c0 = float(d["c0"]); b.save(sys.argv[3], coef=s * d["coef"], c0=1 - s * m * (1 - c0), tau=d["tau"], diag=d["diag"], x=z["x"])
