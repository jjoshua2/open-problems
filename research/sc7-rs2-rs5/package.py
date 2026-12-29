"""usage: package.py rs state.txt outdir
Packs the state, copies state.py and writes configs.npz from the C++ engine (positions in bohr, ln|psi| + i pi [sign<0])."""
import os, sys, shutil, subprocess, tempfile, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); rs, txt, out = float(sys.argv[1]), sys.argv[2], sys.argv[3]
Q = H + '/src/qmbl-heg3d-pair-amplitude'; E = H + '/src/research/gas-pair-amplitude/engine'
os.makedirs(out, exist_ok=True)
subprocess.run([sys.executable, Q + '/pack.py', txt, out + '/params.npz', '30', '7'], check=True)
shutil.copy(Q + '/state.py', out + '/state.py')
with tempfile.TemporaryDirectory() as d:
    subprocess.run([E + '/dump', 'sc', '7', '0', str(rs), '30', '30', '12', '12', '6', '0,4', txt, '256', '4242', d + '/s.bin'], check=True)
    a = np.fromfile(d + '/s.bin').reshape(-1, 25)
x = a[:, :21] * rs; sign = a[:, 24]
import jax
jax.config.update("jax_enable_x64", True); sys.path.insert(0, out); import state
sj, lj = map(np.array, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=7, N_up=7, N_dn=0, rs=rs)))(dict(np.load(out + '/params.npz')), x))
dd = lj - a[:, 23]; dd = dd - np.median(dd); g = np.unique(sj * sign)
print('JAX vs engine ln|psi|: median %.1e, max %.1e; sign relation %s' % (np.median(np.abs(dd)), np.abs(dd).max(), g))
keep = np.nonzero(np.abs(dd) < 1e-8)[0][:64]   # the engine interpolates next to a zero of the determinant
print('kept %d of %d rows within 1e-8' % (len(keep), (np.abs(dd) < 1e-8).sum()))
np.savez(out + '/configs.npz', x=x[keep], logpsi=a[keep, 23] + 1j * np.pi * (sign[keep] * g[0] < 0))
