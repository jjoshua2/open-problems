"""python final.py STATE.npz FOLDER: the numbers of a trained state alone, as FOLDER/params.npz (what state.py and the verifier read), and cfg.npz for the verifier's
logpsi-check: 32 positions with the engine's values.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

import jax.numpy as jnp

from train import *  # finds state.py

import state

s, inst, p = load(sys.argv[1])
p = complete(p)
os.makedirs(sys.argv[2], exist_ok=True)
out = os.path.join(sys.argv[2], 'params.npz')
np.savez_compressed(out, **p)
q = {k: jnp.asarray(v) for k, v in np.load(out).items()}
x = np.concatenate([s['x'][:32], np.random.default_rng(1).random((32, s['x'].shape[1])) * float(inst['params']['rs']) * 3])
a, b = state.build(inst)(q, jnp.asarray(x)), Engine(inst, p, 'double').run(p, x, 0)
y = s['x'][np.random.default_rng(4).choice(len(s['x']), 32, replace=False)]  # positions and values for the verifier's logpsi-check
l, sign, _, _ = Engine(inst, p, 'double').run(p, y, 0)
np.savez(os.path.join(sys.argv[2], 'cfg.npz'), x=y, logpsi=l + 1j * np.pi * (sign < 0))
print(out, '%d bytes, %d trained numbers; state.py and engine differ by %.1e in log|psi|, signs agree: %s' % (os.path.getsize(out), Engine(inst, p).size, np.abs(np.asarray(a[1]) - b[0]).max(), bool((np.asarray(a[0]) == b[1]).all())))
