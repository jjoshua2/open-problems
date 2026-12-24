"""python make_configs.py rs : writes theory/states/sc_54_P_27_27_<rs>/configs.npz (64 uniform configs, logpsi from qmbl-heg3d-pair-amplitude/state.py) and copies params.npz"""
import os, sys, shutil, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "qmbl-heg3d-pair-amplitude")); import state
rs = sys.argv[1]; N = 54; L = (4 * np.pi * N / 3) ** (1 / 3) * float(rs)
out = os.path.join(HERE, "states", f"sc_54_P_27_27_{rs}"); os.makedirs(out, exist_ok=True)
shutil.copy(os.path.join(HERE, "states", f"sc54_rs{rs}.npz"), os.path.join(out, "params.npz"))
q = dict(np.load(os.path.join(out, "params.npz")))
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=27, N_dn=27, rs=float(rs))))
x = np.random.default_rng(123).random((64, 3 * N)) * L
s, l = [np.asarray(a) for a in f(q, x)]
np.savez(os.path.join(out, "configs.npz"), x=x, logpsi=l + 1j * np.pi * (s < 0))
print("wrote", out, "signs -1:", int((s < 0).sum()))
