# SPDX-License-Identifier: Apache-2.0
"""params.npz (+ configs.npz with numba logpsi references) for state_ext_nbf.py from a nbf state (uc, ec, p, w, bb, a, bc).
  HEG_INSTANCE=I python nbf_export.py STATE OUT_PARAMS OUT_CONFIGS"""
import os, sys, json, subprocess
import numpy as np
_z = np.load(sys.argv[1])
if 'c3' in _z.files:
    os.environ.update(J3_M2=str(int(_z['j3_m2'])), J3_M2S=str(int(_z['j3_m2s'])), J3_SPIN=str(int(_z['j3_spin'])))
    if 'j3_table' in _z.files and str(_z['j3_table']): os.environ['J3_TABLE'] = str(_z['j3_table'])
if 'v8' in _z.files:
    os.environ.setdefault('WBF_TABLE', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wbftables', os.path.basename(os.environ['HEG_INSTANCE'])[6:].replace('.json', '.npz')))
    os.environ['WBF_S'] = '0'; os.environ.update(V8_LAM2=repr(float(_z['v8_lam2'])), V8_C=repr(float(_z['v8_c'])), V8_SIGN=repr(float(_z['v8_sign'])))
    assert not ('pf' in _z.files and np.any(_z['pf']) and int(_z['wbf_s']) > 0), 'adapter has no wbf push'
if 'v9' in _z.files:
    os.environ.setdefault('WBF_TABLE', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wbftables', os.path.basename(os.environ['HEG_INSTANCE'])[6:].replace('.json', '.npz')))
    os.environ['WBF_S'] = '0'; os.environ.update(V9_LAM1=repr(float(_z['v9_lam1'])), V9_C=repr(float(_z['v9_c'])), V9_SIGN=repr(float(_z['v9_sign'])), V9_AFIRST=str(int(_z['v9_afirst'])))
    assert not ('pf' in _z.files and np.any(_z['pf']) and int(_z['wbf_s']) > 0), 'adapter has no wbf push'
if 'v10' in _z.files:
    os.environ.setdefault('WBF_TABLE', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wbftables', os.path.basename(os.environ['HEG_INSTANCE'])[6:].replace('.json', '.npz')))
    os.environ['WBF_S'] = '0'; os.environ.update(V10_SIGN=repr(float(_z['v10_sign'])), V10_K=repr(float(_z['v10_k'])))
    assert not ('pf' in _z.files and np.any(_z['pf']) and int(_z['wbf_s']) > 0), 'adapter has no wbf push'
import nbf, nj, j3
import heg2d_sjb as e
st, out, cfg = sys.argv[1:4]; z = np.load(st); P = [np.asarray(z[k], float) for k in ('uc', 'ec', 'p', 'w', 'bb', 'a')]; bc = np.asarray(z['bc'], float) if 'bc' in z.files else np.zeros((nbf.C, nbf.HH))
here = os.path.dirname(os.path.abspath(__file__)); tmp = out + '.base.npz'
np.savez(tmp, uc=P[0], ec=P[1], p=P[2], **({'ends': z['ends']} if 'ends' in z.files else {}))
subprocess.run([sys.executable, os.path.join(here, 'to_ext.py'), tmp, out, cfg], check=True); os.remove(tmp)
q = dict(np.load(out)); q.update(nn_w=P[3], nn_b=P[4], nn_a=P[5])
if np.any(bc): q.update(bf_c=bc)   # a zero backflow is left out: the adapter then skips the (n, n, H, 2) feature block (74: 21 GB in the verifier's Laplacian)
C3 = np.asarray(z['c3'], float) if 'c3' in z.files else np.zeros(0)
if len(C3): q.update(c3=C3, j3_tri=j3.TRI.astype(np.int64), j3_vec=j3.VEC.astype(float))
V8 = np.asarray(z['v8'], float) if 'v8' in z.files else None
if V8 is not None:
    import v8 as v8m
    q.update(v8=V8, v8_lam2=np.float64(v8m.LAM2), v8_c=np.float64(v8m.CPREF), v8_sign=np.float64(v8m.SGN), v8_nsteps=np.zeros(int(V8[2])))
V9 = np.asarray(z['v9'], float) if 'v9' in z.files else None
if V9 is not None:
    import v9 as v9m
    q.update(v9=V9, v9_lam1=np.float64(v9m.LAM1), v9_c=np.float64(v9m.CPREF), v9_sign=np.float64(v9m.SGN), v9_afirst=np.float64(v9m.AFIRST), v9_nsteps=np.zeros(int(V9[5])))
V10 = np.asarray(z['v10'], float) if 'v10' in z.files else None
if V10 is not None:
    import v10 as v10m
    q.update(v10=V10, v10_lam2=np.asarray(v10m.LAMB, float), v10_sign=np.float64(v10m.SGN), v10_k=np.float64(v10m.KAMP), v10_nsteps=np.zeros(int(V10[13])))
np.savez(out, **q)
x = z['ends'][:24] if 'ends' in z.files else np.random.default_rng(0).random((24, e.N, 2))
ref = []
for y in x:
    if V8 is not None:
        import wbf as wbfm
        s, l = v8m.logpsi8(y, P[0], P[1], P[2], nbf.displacement(y, bc), np.zeros(wbfm.NPF), V8); l = l - 2 * V8[1] * v8m.kernel(y)[0]
    elif V9 is not None:
        import wbf as wbfm
        s, l = v9m.logpsi9(y, P[0], P[1], P[2], nbf.displacement(y, bc), np.zeros(wbfm.NPF), V9); l = l + v9m.amp_value(y, V9)[0]
    elif V10 is not None:
        import wbf as wbfm
        s, l = v10m.logpsi10(y, P[0], P[1], P[2], nbf.displacement(y, bc), np.zeros(wbfm.NPF), V10); l = l + v10m.amp_value(y, V10)[0]
    else:
        s, l = nbf.logpsi_bf(y, P[0], P[1], P[2], nbf.displacement(y, bc))
    ref.append(l + nj.correction(y, P[3], P[4], P[5]) + (j3.value(y, C3) if len(C3) else 0.) + 1j * np.pi * (s < 0))
ref = np.asarray(ref); xx = x.reshape(len(x), -1) * e.L; np.savez(cfg, x=xx, logpsi=ref)
import jax; jax.config.update('jax_enable_x64', True)
sys.path.insert(0, here); import state_ext_nbf as ST
fn = ST.build(e.INST); s, l = fn({k: jax.numpy.asarray(v) for k, v in q.items()}, jax.numpy.asarray(xx))
lp = np.asarray(l) + np.log(np.asarray(s).astype(complex))
dre = float(np.max(np.abs(lp.real - ref.real))); dph = float(np.max(np.abs(np.angle(np.exp(1j * (lp.imag - ref.imag))))))
print(json.dumps({'n': len(ref), 'max_abs_dlog_abs': dre, 'max_abs_dphase': dph, 'pass': dre < 1e-6 and dph < 1e-6}))
