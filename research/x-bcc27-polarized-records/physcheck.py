"""Verifier v1.14.3 physics gates (continuity, gradient, kinetic_paths, kinetic_estimators, compression, antisymmetry, twist)
on own VMC samples of a bcc27 state. usage: python physcheck.py rs params.npz [nsamp]"""
import os, sys, numpy as np, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import bcc27 as b, jax, jax.numpy as jnp
from qrec_verify import continuum as cn, molecule as mol
rs = float(sys.argv[1]); pf = sys.argv[2]; ns = int(sys.argv[3]) if len(sys.argv) > 3 else 256
C = b.Cell(rs); P0 = b.init(C)
z = np.load(pf); crystal = "la" in z.files; P0 = b.init(C, crystal)
P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
class M:
    def apply(self, v, x):
        xs = jnp.asarray(x, jnp.float64).reshape(-1, b.N, 3) / rs
        return jax.vmap(lambda q: b.logpsi(C, P, q))(xs)
model = M(); variables = {}
cell = cn.make_cell(3, "bcc", 27, 0, rs); ew = cn.Ewald.build(cell.A)
lp = cn.logpsi_fn(model, variables)
# samples from own Metropolis
LP = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3)).real))
A = jnp.asarray(C.A); ch = 16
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
for it in range(60 + 3 * (ns // ch + 1)):
    x, l, key = sweep(x, l, key, 0.12 * C.L)
    if it >= 60 and it % 3 == 0: S.append(np.asarray(x) * rs)
S = np.concatenate(S)[:ns]
gates = cn.continuity_gates(lp, S[:16], cell.n, cell.dim, cn.heg_path_vector(cell), length=cn.spacing(cell), seed=1, what=" along a cell diagonal")
parts = lambda m: cn.local_energy_parts_fn(model, variables, cell, ew, m)
kp = mol.kinetic_paths(parts, cn.spread_pick(S.reshape(ch, -1, 81), min(len(S), mol.KINETIC_PATHS_SAMPLES)), ("revrev", "fdpsi"), chunk=32, sigma=0.0)
gates.append(kp)
pe = jax.jit(parts("revrev"))
tl, tg = [], []
for i in range(0, len(S), 32):
    _, a, c = pe(jnp.asarray(S[i:i + 32])); tl.append(np.asarray(a)); tg.append(np.asarray(c))
gates.append(mol.kinetic_estimators_gate(np.concatenate(tl), np.concatenate(tg)))
gates.append(cn.compression_gate(lp, S.reshape(ch, -1, 81), cell.n, cell.dim, cell=cell, seed=1))
gates += cn.state_gates(lp, cell, S[:16], seed=1)
# direct boundary-jump test: across minimum-image switch planes of the centred primitive parallelepiped and the WS cell
rng = np.random.default_rng(3); worst = 0.0
latt = [np.array(t, float) @ C.A for t in __import__("itertools").product((-1, 0, 1), repeat=3)]
for trial in range(200):
    x0 = S[trial % len(S)].reshape(27, 3) / rs
    i, j = rng.choice(27, 2, replace=False)
    # parallelepiped face: fractional coord of xj - xi equals 1/2
    f = (x0[j] - x0[i]) @ C.Ainv; k = rng.integers(3)
    tgt = x0[j] + (np.round(f[k]) + 0.5 * rng.choice([-1, 1]) - f[k]) * C.A[k]
    for T in [None] + latt:
        if T is None: mid = tgt; u = C.A[k] / np.linalg.norm(C.A[k])
        else:
            if np.linalg.norm(T) < 1e-9: continue
            mid = x0[i] + T / 2; u = T / np.linalg.norm(T)
        eps = 1e-8
        xa = x0.copy(); xa[j] = mid - eps * u; xb = x0.copy(); xb[j] = mid + eps * u
        v = np.asarray(lp(jnp.asarray(np.stack([xa, xb]).reshape(2, 81) * rs)))
        dl = abs(v[1].real - v[0].real); dph = abs((v[1].imag - v[0].imag + np.pi) % (2 * np.pi) - np.pi)
        if dph < 1.0: worst = max(worst, dl)
out = dict(rs=rs, params=pf, nsamp=len(S), gates=[{k: (v if not isinstance(v, (np.floating, np.bool_)) else v.item()) for k, v in g.items()} for g in gates],
           boundary_jump_max=worst)
for g in gates: print(g["name"], "PASS" if g["pass"] else "FAIL", "%.3e" % g["value"] if np.isfinite(g["value"]) else g["value"], "|", g.get("detail", "")[:230])
print("max boundary jump of log|psi| (excluding node crossings):", worst)
json.dump(out, open(pf.replace(".npz", "") + "_phys.json", "w"), indent=1, default=str)
