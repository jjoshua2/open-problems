"""Reference log psi of a sum over images: make_configs.py's numpy contraction, image by image, signs by counting crossings.
usage: make_configs_sum.py STATE.npz PACKED_SUM.msgpack OUT.npz [n_configs]"""
import sys, runpy, numpy as np, flax
st, packed, out = sys.argv[1:4]; k = sys.argv[4] if len(sys.argv) > 4 else '48'
P = flax.serialization.msgpack_restore(open(packed, 'rb').read())['params']; sys.argv = ['make_configs.py', st, out, k]; G = runpy.run_path('../make_configs.py'); psi, n = G['psi'], G['n']


def crossings(at):                                                # at: new places of the electrons in their old order
    return sum(at[i] > at[j] for i in range(len(at)) for j in range(i + 1, len(at)))


A, X = [], []
for x in np.load(out)['x']:
    dn, up, a, big = x[:n], x[n:], 0.0, 0.0
    for g, c in zip(P['perm'].tolist(), P['chi'].tolist()):
        new = {old: i for i, old in enumerate(g)}                 # the image has at i what x has at g[i]
        s = (-1) ** sum(crossings([new[i] for i in range(n) if q[i]]) for q in (dn, up)); t = c * s * psi([up[i] for i in g], [dn[i] for i in g]); a += t; big = max(big, abs(t))
    if abs(a) < 1e-10 * big: continue                         # a zero that the symmetry itself makes
    X.append(x); A.append(np.log(abs(a)) + 1j * np.pi * (a < 0))
np.savez(out, x=np.array(X), logpsi=np.array(A)); print('sum over', len(P['chi']), 'images, log|psi| from', min(np.real(A)), 'to', max(np.real(A)))
