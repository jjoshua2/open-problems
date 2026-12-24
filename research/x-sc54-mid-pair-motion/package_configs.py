"""usage: package_configs.py rs params.txt outdir : copies params.npz (pack.py, qmax 74) and state.py, writes configs.npz
(64 random positions in bohr). Reference logpsi = ln|psi| + i pi [sign<0] from the JAX state itself; the C++ engine
interpolates next to zeros of a determinant (up to ~1e-3 there), so its values are only printed for comparison."""
import os, sys, shutil, subprocess, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); rs, txt, out = float(sys.argv[1]), sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
subprocess.run([sys.executable, H + '/qmbl-heg3d-pair-amplitude/pack.py', txt, out + '/params.npz', '74', '27'], check=True, capture_output=True)
shutil.copy(H + '/qmbl-heg3d-pair-amplitude/state.py', out + '/state.py')
N = 54; L = (4 * np.pi * N / 3) ** (1 / 3) * rs; x = np.random.default_rng(int(rs * 100) + 7).random((64, 3 * N)) * L
o = subprocess.run([H + '/gas-pair-amplitude/engine/value', 'sc', '27', '27', str(rs), '74', '74', '12', '12', '7', '4', txt], input="\n".join(" ".join("%.17g" % a for a in r / rs) for r in x), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4)
import jax
jax.config.update("jax_enable_x64", True); sys.path.insert(0, out); import state
sj, lj = map(np.array, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=27, N_dn=27, rs=rs)))(dict(np.load(out + '/params.npz')), x))
dd = lj - o[:, 0]; dd = dd - np.median(dd); d = np.abs(dd); print('JAX vs engine: median %.1e, max %.1e, n>1e-6 %d; signs equal up to global: %s' % (np.median(d), d.max(), (d > 1e-6).sum(), len(set(np.sign(sj * o[:, 1]))) == 1))
np.savez(out + '/configs.npz', x=x, logpsi=lj + 1j * np.pi * (sj < 0)); print('packaged', out)
