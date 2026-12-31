"""a determinant state (cbf) as a paired one without pairs, for the response engine: c2p.py state.npz out.npz"""
import sys, numpy as np, cbf, ppf
s, d = cbf.load(sys.argv[1]); q = np.linalg.qr(s.Phi)[0]; ppf.State(s, ppf.slater(q)).save(sys.argv[2], x=d["x"][:256], it=0)
