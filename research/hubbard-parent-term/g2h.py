"""features by kind of hop (sample.py) -> response, 1, whole local energy, the format of pfitw.py: g2h.py in.npz out.npz state.npz"""
import sys, numpy as np
z = np.load(sys.argv[1]); f, h = z["f"].astype(float), z["fh"].astype(float); x = np.load(sys.argv[3], allow_pickle=True)["x"]
np.savez(sys.argv[2], f=np.c_[f[:, :-9], f[:, -9:].sum(1)], fh=np.c_[h[:, :-9], h[:, -9:].sum(1)], e=z["e"], ch=z["ch"], L=z["L"], ncl=z["ncl"], x=x)
