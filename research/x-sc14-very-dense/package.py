"""python package.py ckpt.npz N rs outdir : writes params.npz and configs.npz (64 engine samples) for the verifier"""
import os, sys, json, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE,'..','dress-3d'))
import fn3
ck, N, rs, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
g = fn3.Gas(N, rs); z = np.load(ck); P = {k: z[k] for k in fn3.KEYS}
os.makedirs(out, exist_ok=True); np.savez(os.path.join(out, 'params.npz'), **{k: np.asarray(v, float) for k, v in P.items()})
xs, _ = g.sample(P, g.start(64, 123), 123, 60, 1, 10, 0.05); x = xs[:, -1]; o = g.ev(P, x)
np.savez(os.path.join(out, 'configs.npz'), x=x.reshape(64, -1) * rs, logpsi=o['val'] + 1j * np.pi * (o['sign'] < 0))
print('packaged', out)
