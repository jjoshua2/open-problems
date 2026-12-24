"""Verifier v1.14.3 kinetic_paths + kinetic_estimators gates on own Metropolis samples. usage: python kincheck.py rs params.npz [nsamp]"""
import os, sys, numpy as np, jax, jax.numpy as jnp, resource
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import bcc27 as b
from qrec_verify import continuum as cn, molecule as mol
rs = float(sys.argv[1]); pf = sys.argv[2]; ns = int(sys.argv[3]) if len(sys.argv) > 3 else 64
C = b.Cell(rs); z = np.load(pf); P0 = b.init(C, "la" in z.files); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
class M:
    def apply(self, v, x):
        xs = jnp.asarray(x, jnp.float64).reshape(-1, b.N, 3) / rs
        return jax.vmap(lambda q: b.logpsi(C, P, q))(xs)
cell = cn.make_cell(3, "bcc", 27, 0, rs); ew = cn.Ewald.build(cell.A)
LP = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3)).real))
A = jnp.asarray(C.A); ch = 8
def sweep(x, l, key, step):
    for j in range(b.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, b.N, 3).at[:, j].add(step * jax.random.normal(k1, (ch, 3)))
        f = prop @ jnp.asarray(C.Ainv); prop = ((f - jnp.floor(f)) @ A).reshape(-1, 81)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (ch,))) < 2 * (l2 - l)
        x = jnp.where(u[:, None], prop, x); l = jnp.where(u, l2, l)
    return x, l, key
sweep = jax.jit(sweep)
key = jax.random.key(11); x = (jax.random.uniform(key, (ch, b.N, 3)) @ A).reshape(ch, 81); l = LP(x)
S = []
for it in range(50 + 3 * (ns // ch + 1)):
    x, l, key = sweep(x, l, key, 0.12 * C.L)
    if it >= 50 and it % 3 == 0: S.append(np.asarray(x) * rs)
S3 = np.stack(S, 1)[:, : ns // ch]; S = S3.reshape(-1, 81)
parts = lambda m: cn.local_energy_parts_fn(M(), {}, cell, ew, m)
kp = mol.kinetic_paths(parts, cn.spread_pick(S3, len(S)), ("revrev", "fdpsi"), chunk=8, sigma=0.0)
print("kinetic_paths", "PASS" if kp["pass"] else "FAIL", kp["detail"], flush=True)
pe = jax.jit(parts("revrev")); tl, tg = [], []
for i in range(0, len(S), 8):
    _, a, c = pe(jnp.asarray(S[i:i+8])); tl.append(np.asarray(a)); tg.append(np.asarray(c))
ke = mol.kinetic_estimators_gate(np.concatenate(tl), np.concatenate(tg))
print("kinetic_estimators", "PASS" if ke["pass"] else "FAIL", ke["detail"], flush=True)
print("peak RSS MB %.0f" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), flush=True)
