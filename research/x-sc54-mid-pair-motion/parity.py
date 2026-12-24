"""python parity.py rs : pack theory state (qmax 74), compare ln|psi| of JAX state.py and C++ engine (ranges 74 74 12 12 7 4) on 64 random configs"""
import os, sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + '/qmbl-heg3d-pair-amplitude'); import state
rs = sys.argv[1]; txt = H + '/states/sc54_rs%s.txt' % rs; os.makedirs(H + '/pack', exist_ok=True); npz = H + '/pack/sc54_rs%s.npz' % rs
print(subprocess.run([sys.executable, H + '/qmbl-heg3d-pair-amplitude/pack.py', txt, npz, '74', '27'], capture_output=True, text=True).stdout.strip())
N = 54; L = (4 * np.pi * N / 3) ** (1 / 3) * float(rs); x = np.random.default_rng(int(float(rs) * 100) + 7).random((64, 3 * N)) * L
o = subprocess.run([H + '/gas-pair-amplitude/engine/value', 'sc', '27', '27', rs, '74', '74', '12', '12', '7', '4', txt], input="\n".join(" ".join("%.17g" % a for a in r / float(rs)) for r in x), capture_output=True, text=True).stdout.split()
o = np.array(o, float).reshape(-1, 4)
sj, lj = map(np.array, state.build(dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=27, N_dn=27, rs=float(rs))))(dict(np.load(npz)), x))
dd = lj - o[:, 0]; dd = dd - np.median(dd); d = np.abs(dd)
print('rs', rs, 'JAX vs engine: median %.2e, max %.2e; n>1e-6: %d; signs equal up to global: %s' % (np.median(d), d.max(), (d > 1e-6).sum(), len(set(np.sign(sj * o[:, 1]))) == 1))
