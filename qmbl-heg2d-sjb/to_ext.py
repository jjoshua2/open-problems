# SPDX-License-Identifier: Apache-2.0
"""(uc, ec, p) of heg2d_sjb -> parameters of state_ext.py (JAX, bohr units, for the official verifier), plus a
logpsi parity check on configurations sampled with heg2d_sjb (QMBL logpsi-check criterion) and a configs.npz.
  HEG_INSTANCE=inst.json python to_ext.py final.npz params.npz configs.npz [samples.npz]"""
import sys, json, numpy as np
import heg2d_sjb as e
src, out, cfg = sys.argv[1:4]
z = np.load(src); u, c, p = z['uc'], z['ec'], z['p']; L = e.L; Lc = L / 2
l9 = np.arange(9); l8 = np.arange(8)
a_par = u[0] / Lc ** (l9 + 3); a_anti = u[1] / Lc ** (l9 + 3)
q = {'u_par': np.concatenate([a_par[:1], a_par[2:]]), 'u_anti': np.concatenate([a_anti[:1], a_anti[2:]]),
     'eta_par': c[0] / Lc ** (l8 + 3), 'eta_anti': c[1] / Lc ** (l8 + 3),
     'p': p[:8].copy(), 'ps': p[8:16].copy(), 'w': np.array([p[16] / L ** 2])}
np.savez(out, **q)
back = e.from_patunz(q)
print('roundtrip', max(float(np.max(np.abs(a - b))) for a, b in zip(back, (u, c, p))))
import jax; jax.config.update('jax_enable_x64', True)
sys.path.insert(0, '/workspace/hubbard/heg'); import state_ext as ST
if len(sys.argv) > 4 and 'ends' in np.load(sys.argv[4]).files: x = np.load(sys.argv[4])['ends'][:24]
else: x = z['ends'][:24] if 'ends' in z.files else np.random.default_rng(0).random((24, e.N, 2))
ref = []
for a in x:
    s, l = e.logpsi(a, u, c, p); ref.append(l + 1j * np.pi * (s < 0))
ref = np.asarray(ref); xx = x.reshape(len(x), -1) * L
np.savez(cfg, x=xx, logpsi=ref)
fn = ST.build(e.INST); s, l = fn({k: jax.numpy.asarray(v) for k, v in q.items()}, jax.numpy.asarray(xx))
lp = np.asarray(l) + np.log(np.asarray(s).astype(complex))
dre = float(np.max(np.abs(lp.real - ref.real))); dph = float(np.max(np.abs(np.angle(np.exp(1j * (lp.imag - ref.imag))))))
print(json.dumps({'n': len(ref), 'max_abs_dlog_abs': dre, 'max_abs_dphase': dph, 'pass': dre < 1e-6 and dph < 1e-6}))
