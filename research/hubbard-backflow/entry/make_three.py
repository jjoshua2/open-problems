"""Package of the sum over three stripe positions: make_three.py one_position_package out. The reference values come from the training engine, the shifts and signs from rshift.py"""
import json, os, shutil, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here)); import cbf, rbf, rshift
a, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True); [shutil.copy(f"{a}/{f}", out) for f in ("state.npz", "instance.json")]; st, R, c, c0, d = rbf.load(f"{out}/state.npz"); z = np.load(f"{a}/configs.npz"); L = st.geo.L; ly = st.geo.ly; q = np.ascontiguousarray(2 * z["x"][:, :L] + z["x"][:, L:], np.int8); cls = cbf.classes(st.geo, freeze=("O", "J"))
l, s = [], []
for b in range(3): y = rshift.shift(q, ly, -b); u, v = rshift.value(R, c, c0, y, cls); l.append(u); s.append(v * rshift.sign(q, ly, -b))
l, s = np.array(l), np.array(s); t = l.max(0); v = (np.sqrt([1.0, 2.0, 1.0])[:, None] * s * np.exp(l - t)).sum(0); np.savez(f"{out}/configs.npz", x=z["x"], logpsi=t + np.log(abs(v)) + 1j * np.pi * (v < 0)); print("largest share of one copy", (abs(s * np.exp(l - t)).max(0) / abs(v)).max(), "negative", (v < 0).sum())
