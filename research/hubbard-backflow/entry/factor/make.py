"""Verifier files from a cbf state and the factor's numbers: make.py state.npz instance.json out_dir m_per_site q t. Writes state.npz and configs.npz (48 configurations with log Psi and the local energy
of Psi from factor.py) and copies the instance."""
import os, shutil, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "..")); import cbf, factor as fa, hubbf as H
st, d = cbf.load(sys.argv[1]); out = sys.argv[3]; m, q, t = map(float, sys.argv[4:7]); L = st.geo.L; m *= L; os.makedirs(out, exist_ok=True); shutil.copy(sys.argv[2], f"{out}/instance.json")
np.savez(f"{out}/state.npz", geo=[st.geo.lx, st.geo.ly], U=st.U, t2=st.t2, m=m, q=q, t=t, **{k: getattr(st, k) for k in cbf.KEYS})
x = d["x"][:48].astype(np.int8).copy(); T = fa.table(st, x); E, _ = fa.energies(T, m, q, t); _, _, l, s = fa.local(st, x); f = fa.factor(T[0], T[1], m, q, t); np.savez(f"{out}/configs.npz", x=np.concatenate([x >> 1, x & 1], 1).astype(np.int8), logpsi=l + np.log(np.abs(f)) + 1j * np.pi * (s * np.sign(f) < 0), eloc=E)
sys.path.insert(0, here); import host_state; y = host_state.build(f"{out}/state.npz")(np.concatenate([x >> 1, x & 1], 1)); print("host against factor.py:", np.abs(np.exp(y - np.load(f"{out}/configs.npz")["logpsi"]) - 1).max())
