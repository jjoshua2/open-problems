"""python forecast2.py STATE.npz OUT.npz CHUNKS: what would the joint motion of two electrons, the same for all pairs whatever their spins, gain in the spin-pure state with all its numbers free to follow"""
import sys, os, re, json, time
import numpy as np, jax, jax.numpy as jnp
HERE = os.environ['PAIR_MOTION']  # the folder qmbl-heg2d-pair-motion, with spin_pure.patch
sys.path[:0] = [HERE + '/train', HERE]
from vmc import *
from engine import Engine
f, out, chunks = sys.argv[1], sys.argv[2], int(sys.argv[3])
s = dict(np.load(f, allow_pickle=True)); kw = json.loads(str(s['cfg'])); c = make_cfg(**kw)
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
keys = [str(k) for k in s['keys']]
p = unflat(s['avg'], p, keys)
E, N = Engine(c, p), 8192
n, nup, rs, L, box = c.n, c.nup, c.rs, c.L, c.L * c.rs
cap2 = 25 * (5 / c.rs) ** 1.55
rng = np.random.default_rng(5)
# the state with the new terms
src = open(HERE + '/state.py').read()
a = "            sign, logabs = sign * jnp.sign(q), logabs + jnp.log(jnp.abs(q))\n"
assert src.count(a) == 1
src = src.replace(a, "            return news(x.reshape(n, 2) / rs, X) / q\n")
i = src.index("    def spin_zero(p, x):")
new = '''
    K_ = 10
    def news(x, Y):
        """trace and line part of T (one derivative on each of two electrons) and of S (two on one of them), for all pairs: 4 x K functions"""
        d = x[:, None] - x[None]
        d = d - L * jnp.round(d / L)
        r2 = jnp.where(off, jnp.sum(d * d, -1), 1.0); r = jnp.sqrt(r2)
        c_ = jnp.arange(K_) * H_KNOT
        B = (jnp.exp(-((r[..., None] - c_) ** 2) / (2 * W_KNOT**2)) + jnp.exp(-((r[..., None] + c_) ** 2) / (2 * W_KNOT**2))) * (jnp.maximum(1 - r2 / Lc**2, 0.0) ** 3 * offd)[..., None]
        line = -jnp.expm1(-r2 / PAIR_CORE**2) / r2
        G, S2 = [], []
        for y, k in ((Y[:nup], ks[0]), (Y[nup:], ks[1])):
            ph = y @ k.T
            C, Si = jnp.cos(ph), jnp.sin(ph)
            inv = jnp.linalg.inv(jnp.concatenate([jnp.ones((y.shape[0], 1)), C, Si], 1))
            z0 = jnp.zeros((y.shape[0], 1))
            G.append([jnp.concatenate([z0, -Si * k[:, a], C * k[:, a]], 1) @ inv for a in (0, 1)])
            S2.append([jnp.sum(jnp.concatenate([z0, -C * k[:, a] * k[:, b], -Si * k[:, a] * k[:, b]], 1) * inv.T, 1) for a, b in ((0, 0), (0, 1), (1, 1))])
        g = [jnp.concatenate([jnp.diag(G[0][a]), jnp.diag(G[1][a])]) for a in (0, 1)]
        zz = jnp.zeros((nup, n - nup))
        full = [jnp.block([[G[0][a], zz], [zz.T, G[1][a]]]) for a in (0, 1)]  # 0 between unlike spins
        t = [[g[a][:, None] * g[b][None] - full[a] * full[b].T for b in (0, 1)] for a in (0, 1)]
        dx, dy = d[..., 0], d[..., 1]
        dot = t[0][0] + t[1][1]
        along = dx * dx * t[0][0] + dx * dy * (t[0][1] + t[1][0]) + dy * dy * t[1][1]
        xx, xy, yy = [(lambda v: v[:, None] + v[None])(jnp.concatenate([S2[0][a], S2[1][a]])) for a in range(3)]
        fs = (dot, line * (along - 0.5 * r2 * dot), xx + yy, line * (dx * dx * xx + 2 * dx * dy * xy + dy * dy * yy - 0.5 * r2 * (xx + yy)))
        return jnp.concatenate([jnp.einsum('ijk,ij->k', B, f_) / 2 for f_ in fs])

'''
src = src[:i] + new + src[i:]
src = src.replace("return jax.vmap(lambda y: (spin_zero if 'spin0' in params else single)(params, y))(x)", "return jax.lax.map(lambda y: single(params, y), x, batch_size=256)")
mod = {'__name__': 'probe'}; exec(compile(src, 'probe', 'exec'), mod)
inst = dict(params=dict(N_up=nup, N_dn=n - nup, rs=rs))
pj = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}

f_new = jax.jit(mod['build'](inst))
q = {k: jnp.asarray(v) for k, v in p.items()}
keys = [k for k in keys if k not in ('ce', 'f0', 'f2', 'e0', 'e2')]
order, twin = [], []
for k in keys:
    i_, j_ = E.where[k]; tw = p[k].ndim > 1 and p[k].shape[0] == 2 and k[:2] in ('u', 'u1', 'u2', 'ws', 'wv', 'wt', 'et'); m_ = (j_ - i_) // 2 if tw else j_ - i_
    order.append(np.arange(j_ - m_, j_)); twin.append(np.arange(i_, i_ + m_) if tw else np.arange(*E.where['ce']) if k == 'cq' else np.full(m_, -1))
order, twin = np.concatenate(order), np.concatenate(twin)
x, mc, guide = np.resize(s['x'], (N, s['x'].shape[1])), float(s['mc']), 0.0
x, _ = E.sample(p, x, mc, 30, cap2, rng.integers(2**62), 0.0)
g = E.run(p, x[:4096], 1)[2]
guide = 1 / np.median((g**2).sum(1))
def numbers(x):
    o = E.run(p, x, 2)
    O, w = o[3][:, order], 1 / (1 + guide * (o[2] ** 2).sum(1))
    O[:, twin >= 0] += o[3][:, twin[twin >= 0]]
    T = np.asarray(f_new(q, jnp.asarray(x)))
    return np.concatenate([O, T.astype(np.float32)], 1), w
t0 = time.time()
m = np.asarray(f_new(q, jnp.asarray(x[:16])))
print('new functions', m.shape, 'first walker', np.round(m[0], 3), 't %.0f' % (time.time() - t0), flush=True)
P = len(order) + m.shape[1]
acc = [dict(S=np.zeros((P, P)), D=np.zeros((P, P)), F=np.zeros(P), m=np.zeros(P), Fe=np.zeros(P), w=0.0, e=0.0, dd=0.0, n=0) for _ in range(2)]
x, _ = E.sample(p, x, mc, 20, cap2, rng.integers(2**62), guide)
for k in range(chunks):
    t0 = time.time()
    x, ac = E.sample(p, x, mc, 12, cap2, rng.integers(2**62), guide)
    e = E.energy(p, x)[0]
    O, w = numbers(x)
    med = np.median(e); b = np.median(abs(e - med))
    ec = np.clip(e, med - 50 * b, med + 50 * b)
    a = acc[k % 2]
    mean = (w @ O / w.sum()).astype(np.float32)
    eb = w @ ec / w.sum()
    Oc = O - mean
    a['S'] += (Oc * w[:, None].astype(np.float32)).T @ Oc / w.sum()
    a['F'] += -(w * (ec - eb)) @ Oc / w.sum()
    for step, part in ((0.01, 0.15), (1.0, 1.0)):
        y, _ = E.sample(p, x, step * mc, 1, cap2, rng.integers(2**62), guide)
        d = y - x; d -= box * np.round(d / box)
        Oz, v = numbers(y); v = np.sqrt(v * w)
        Oz = (Oz - O) * np.sqrt(v)[:, None].astype(np.float32)
        a['D'] += (Oz.T @ Oz) * part / (2 * v @ (d * d).mean(1))
    a['n'] += 1; a['e'] += eb
    x = y
    print(k, 'E %.2f median %.2f acc %.2f t %.0f' % (eb / n * 1e6, med / n * 1e6, ac, time.time() - t0), flush=True)
    if k % 2: np.savez(out + '.tmp.npz', no=len(order), **{f'{q_}{i}': np.asarray(a[q_] / a['n'], np.float32 if q_ in 'SD' else float) for i, a in enumerate(acc) for q_ in 'SDF'}); os.replace(out + '.tmp.npz', out)
