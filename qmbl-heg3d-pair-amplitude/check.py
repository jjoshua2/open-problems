"""state.py against the C++ engine at random positions. usage: check.py N_up N_dn rs params.npz params.txt 24,24,6,6,3,4,4 (the ranges of the engine)"""
import pathlib, subprocess, sys
import jax, numpy as np
jax.config.update("jax_enable_x64", True)
import state

nu, nd, rs, npz, txt, ranges = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6].split(",")
N = nu + nd; L = (4 * np.pi * N / 3)**(1 / 3)
f = state.build(dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=nu, N_dn=nd, rs=rs)))
x = np.random.default_rng(1).random((32, 3 * N)) * L * 1.7
s, l = map(np.array, f(dict(np.load(npz)), x * rs))
engine = pathlib.Path(__file__).resolve().parent.parent / "research/gas-pair-amplitude/engine/value"
o = subprocess.run([engine, str(nu), str(nd), str(rs), *ranges, txt], input="\n".join(" ".join("%.17g" % a for a in r) for r in x), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4); d = l - o[:, 0]
print("ln psi: offset %.6f, largest deviation %.1e; signs equal up to one global: %s" % (d.mean(), np.abs(d - d.mean()).max(), len(set(s * o[:, 1])) == 1))
