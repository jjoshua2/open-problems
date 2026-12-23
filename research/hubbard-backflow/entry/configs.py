"""Configurations with log psi from the training engine, for op_verify.py logpsi-check: configs.py trained.npz out.npz [n]"""
import os, sys, numpy as np; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import pbf
st, d = pbf.load(sys.argv[1]); c = d["x"][:int(sys.argv[3]) if len(sys.argv) > 3 else 48]; _, l, s, _, _ = st.evaluate(c, eloc=False); np.savez_compressed(sys.argv[2], x=np.concatenate([(c >> 1) & 1, c & 1], 1).astype(np.int8), logpsi=l + 1j * np.pi * (s < 0))
