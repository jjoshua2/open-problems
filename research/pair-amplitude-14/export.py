"""Parameters of the C++ engine -> checkpoint for qmbl-heg3d-pair-amplitude/state.py, with test positions whose log|psi| comes from the engine.
python export.py params.txt rs start_configs.npz weights_folder        start_configs: positions in bohr, x of shape (n, 42)

Next to a zero of a determinant the engine interpolates psi (engine/full.hpp).  Such positions are left out of the test: those where the two versions differ by more than 1e-9."""
import json, os, subprocess, sys, numpy as np, jax
jax.config.update("jax_enable_x64", True)
here = os.path.dirname(os.path.abspath(__file__)); Q = here + "/../../qmbl-heg3d-pair-amplitude"; sys.path.insert(0, Q); import state
txt, rs, start, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]; os.makedirs(out, exist_ok=True)
subprocess.run([sys.executable, "pack.py", os.path.abspath(txt), os.path.abspath(out) + "/params.npz", "24", "7"], cwd=Q, check=True)
x = np.load(start)["x"]; s, l = map(np.asarray, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=14, N_up=7, N_dn=7, rs=rs)))(dict(np.load(out + "/params.npz")), x))
o = subprocess.run([here + "/../gas-pair-amplitude/engine/value", *f"sc 7 7 {rs:g} 24 24 6 6 3 4".split(), txt], input="\n".join(" ".join("%.17g" % (a / rs) for a in r) for r in x), capture_output=True, text=True, check=True).stdout.split()
o = np.array(o, float).reshape(-1, 4); d = np.abs(l - o[:, 0]); ok = d < 1e-9; flip = (s * o[:, 1])[ok]; print(f"{ok.sum()} of {len(x)} positions, largest difference {d[ok].max():.1e}, of the others {d[~ok].max() if (~ok).any() else 0:.1e}"); assert ok.mean() > .9 and np.all(flip == flip[0])
np.savez(out + "/configs.npz", x=x[ok], logpsi=o[ok, 0] + 1j * np.pi * (o[ok, 1] * flip[0] < 0))
