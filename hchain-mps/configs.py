"""Configurations and reference amplitudes for op_verify.py logpsi-check: Metropolis samples of the state, and log psi
contracted block by block in numpy from the state DMRG stored, not from the packed parameter file.
usage: configs.py INSTANCE.json DMRGDIR TAG PARAMS.msgpack OUT.npz"""
import sys, json, os, numpy as np
sys.path[:0] = [os.environ['QMBL_VERIFIER'], os.path.dirname(os.path.abspath(__file__))]
import jax; jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from pyblock2.algebra.io import MPSTools
from qrec_verify import score as SC
import hchain_mps as M
f, out, tag, params, dst = sys.argv[1:6]
n = json.load(open(f))['n_sites']; B = 32
v = jax.tree_util.tree_map(jnp.asarray, SC.load_variables(params)); fn = jax.jit(M.build_model().apply)
x = np.zeros((B, 2*n), np.int8); x[:, :n:2] = 1; x[:, n+1::2] = 1; l = np.array(fn(v, x).real); r = np.random.default_rng(7); b = np.arange(B)
for t in range(40*n):
    y = x.copy(); o = n*r.integers(0, 2, B); i = r.integers(0, n-1, B); y[b, o+i], y[b, o+i+1] = x[b, o+i+1], x[b, o+i]
    q = np.array(fn(v, y).real); ok = np.log(r.random(B)) < 2*(q-l); x[ok] = y[ok]; l[ok] = q[ok]
d = DMRGDriver(scratch=out+'/tmp', symm_type=SymmetryTypes.SU2, n_threads=1, stack_mem=1 << 30)
d.initialize_system(n_sites=n, n_elec=n, spin=0)
ket = d.copy_mps(d.load_mps(tag=tag, nroots=1), tag='Y'+tag)
if ket.dot != 1: ket = d.adjust_mps(ket, dot=1)[0]
P = MPSTools.from_block2(d.mps_change_to_sz(ket, 'YZ'+tag))
q = lambda l: (int(l.n), int(l.twos)); T = []
for i, t in enumerate(P.tensors):
    z = {}
    for k in t.blocks:
        a = np.asarray(k.reduced); lab = [q(j) for j in k.q_labels]
        if i == 0 and a.ndim == 2: lab, a = [(0, 0)] + lab, a[None]
        elif i == n-1 and a.ndim == 2: a = a[..., None]
        z[lab[0], lab[1]] = a[:, 0, :]
    T.append(z)
ref = []
for c in x:
    dn, up = c[:n].astype(int), c[n:].astype(int); w = np.ones((1, 1)); g = 0.0; N = Z = 0
    for i in range(n):
        w = w @ T[i][(N, Z), (up[i]+dn[i], up[i]-dn[i])]; k = abs(w).max(); w = w/k; g += np.log(k); N += up[i]+dn[i]; Z += up[i]-dn[i]
    swaps = sum(dn[i]*up[:i+1].sum() for i in range(n))     # up_0 dn_0 up_1 ... to dn_0 dn_1 ... up_0 up_1 ...
    s = w[0, 0]*(-1)**swaps; ref.append(g + np.log(abs(s)) + 1j*np.pi*(s < 0))
np.savez(dst, x=x, logpsi=np.array(ref)); print(dst, x.shape, 'largest difference', abs(np.exp(np.array(ref)-np.asarray(fn(v, x)))-1).max())
