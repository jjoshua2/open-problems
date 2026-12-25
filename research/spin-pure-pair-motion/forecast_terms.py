"""python forecast.py STATE.npz OUT.npz CHUNKS: what would lifts of equal spins (with exchange) and spin forces with exchange (tp) gain in the pair-motion state, with all its present numbers free to follow"""
import sys, os, re, json, time
import numpy as np, jax, jax.numpy as jnp
HERE = os.environ['PAIR_MOTION']  # the folder qmbl-heg2d-pair-motion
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
    TOUCH = (1.5, 2.4)
    t_, Q_ = law_table(nup, n - nup)
    uu = 4 * np.pi / n
    tabs = []
    for w_, m_ in zip(t_, (nup, n - nup)):
        order = np.argsort(w_['q'], kind='stable'); cnt = np.bincount(w_['q'], minlength=len(Q_)); w0 = cnt.max()
        at = np.zeros((len(Q_), w0), int); on = np.zeros((len(Q_), w0)); pos = np.cumsum(cnt) - cnt
        for g_ in range(len(Q_)):
            at[g_, :cnt[g_]] = order[pos[g_]:pos[g_] + cnt[g_]]; on[g_, :cnt[g_]] = 1
        m, _ = _grid(14); m = m[np.argsort((m**2).sum(1), kind='stable')]
        h = np.array([g for g in m[:m_] if _half(g)]); kk = np.concatenate([m[:1], h, -h])
        mid = w_['s'][:, None] * (w_['K'][w_['a']] + kk[w_['k']]) / 2
        X_ = np.exp(-np.multiply.outer(uu * (Q_**2).sum(1), np.array(LAW_S)))[:, None, None] - np.exp(-np.multiply.outer(uu * ((mid[at][:, :, None] + mid[at][:, None]) ** 2).sum(-1), np.array(LAW_S)))
        g = np.exp(-np.multiply.outer(uu * w_['d'][at], np.array(LAW_B))) * on[..., None]
        tabs.append((w_, at, X_, g, (kk, w_)))

    def news(x, Y):
        eq = 0.0
        for (w, at, X_, g, _), y, k in zip(tabs, (Y[:nup], Y[nup:]), ks):
            r = lifted(y, k, w['K'], np.sqrt(np.pi * n))[w['a'], w['k']]
            r = jnp.real(r) + 1j * w['s'] * jnp.imag(r)
            for v in (jnp.real(r)[at], jnp.imag(r)[at]):
                gv = g * v[..., None]
                eq = eq + jnp.einsum('qib,qjb,qijs->bs', gv, gv, X_) / (np.pi * n)
        d = x[:, None] - x[None]
        d = d - L * jnp.round(d / L)
        r2 = jnp.where(off, jnp.sum(d * d, -1), 1.0); r = jnp.sqrt(r2)
        cut = jnp.maximum(1 - r2 / Lc**2, 0.0) ** 3
        near = jnp.exp(-r[..., None] * np.sqrt(rs) / np.array(TOUCH))
        c_ = jnp.arange(8) * H_KNOT
        far = jnp.exp(-((r[..., None] - c_) ** 2) / (2 * W_KNOT**2)) + jnp.exp(-((r[..., None] + c_) ** 2) / (2 * W_KNOT**2))
        B = jnp.concatenate([near, far], -1) * (cut * offd)[..., None]
        M = []
        for y, k in zip((Y[:nup], Y[nup:]), ks):
            ph = y @ k.T
            M.append(jnp.concatenate([jnp.ones((y.shape[0], 1)), jnp.cos(ph), jnp.sin(ph)], 1))
        P = (M[1] @ jnp.linalg.inv(M[0])).T * (M[0] @ jnp.linalg.inv(M[1]))
        like = (B * ms[..., None]).sum((0, 1)) / 2
        ex = (B[:nup, nup:] * P[..., None]).sum((0, 1))
        un = B[:nup, nup:].sum((0, 1))
        return jnp.concatenate([eq.ravel(), like + (un - ex) / 2, ex])

'''
src = src[:i] + new + src[i:]
src = src.replace("return jax.vmap(lambda y: (spin_zero if 'spin0' in params else single)(params, y))(x)", "return jax.lax.map(lambda y: single(params, y), x, batch_size=256)")
mod = {'__name__': 'probe'}; exec(compile(src, 'probe', 'exec'), mod)
inst = dict(params=dict(N_up=nup, N_dn=n - nup, rs=rs))
pj = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}

f_new = jax.jit(mod['build'](inst))
q = {k: jnp.asarray(v) for k, v in p.items()}
order = np.concatenate([np.arange(*E.where[k]) for k in keys])
x, mc, guide = np.resize(s['x'], (N, s['x'].shape[1])), float(s['mc']), 0.0
x, _ = E.sample(p, x, mc, 30, cap2, rng.integers(2**62), 0.0)
g = E.run(p, x[:4096], 1)[2]
guide = 1 / np.median((g**2).sum(1))
def numbers(x):
    o = E.run(p, x, 2)
    O, w = o[3][:, order], 1 / (1 + guide * (o[2] ** 2).sum(1))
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
