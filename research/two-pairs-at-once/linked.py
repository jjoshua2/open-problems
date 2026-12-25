"""second order of the pair operator: x2 = (x^ x^ D D) / (D D) with x^ = joint motion (T, S at fixed bare distances) + lifts, by brute force at 26 or 42 electrons.
python linked.py FOLDER INSTANCE CHUNKS : gain forecast of adding it to a trained state, only with the relaxations 1/q, pm/q, lifts/q"""
import os, sys, json, time
import numpy as np
HERE = '/home/user/open-problems/qmbl-heg2d-pair-motion'
sys.path[:0] = [HERE + '/train', HERE]
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
src = open(HERE + '/state.py').read()
a = "            sign, logabs = sign * jnp.sign(q), logabs + jnp.log(jnp.abs(q))\n"
assert src.count(a) == 1
src = src.replace(a, "            return linked(p, x.reshape(n, 2) / rs, X)\n")
i = src.index("    def spin_zero(p, x):")
new = '''
    def weights(p, x):
        """the matrix WT with x^_pm F = sum WT[a, b] d_a d_b F, at fixed bare distances"""
        d = x[:nup, None] - x[None, nup:]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d * d, -1); r = jnp.sqrt(r2)
        c = jnp.arange(p['f0'].size) * H_KNOT
        B = (jnp.exp(-((r[..., None] - c) ** 2) / (2 * W_KNOT**2)) + jnp.exp(-((r[..., None] + c) ** 2) / (2 * W_KNOT**2))) * (jnp.maximum(1 - r2 / Lc**2, 0.0) ** 3)[..., None]
        line = -jnp.expm1(-r2 / PAIR_CORE**2) / r2
        one = jnp.eye(2)
        dd = d[..., None] * d[..., None, :]
        T = ((B @ p['f0'])[..., None, None] * one + ((B @ p['f2']) * line)[..., None, None] * (dd - 0.5 * r2[..., None, None] * one))
        S = ((B @ p['e0'])[..., None, None] * one + ((B @ p['e2']) * line)[..., None, None] * (dd - 0.5 * r2[..., None, None] * one))
        W = jnp.zeros((n, n, 2, 2))
        W = W.at[:nup, nup:].set(T / 2).at[nup:, :nup].set(jnp.transpose(T, (1, 0, 3, 2)) / 2)
        k = jnp.arange(n)
        W = W.at[k, k].set(jnp.concatenate([S.sum(1), S.sum(0)]))
        return W.transpose(0, 2, 1, 3).reshape(2 * n, 2 * n)

    tab = lift_table(nup, n - nup, int(instance['count']))
    nk = nup
    full = dict(K=np.concatenate([tab['K'][0], -tab['K'][0]]), L=np.concatenate([tab['K'][1], -tab['K'][1]]))
    h = (nup - 1) // 2
    minus = lambda k: np.where(k == 0, 0, np.where(k <= h, k + h, k - h))
    ta = np.concatenate([tab['a'], tab['a'] + len(tab['K'][0])]); tb = np.concatenate([tab['b'], tab['b'] + len(tab['K'][1])])
    tk = np.concatenate([tab['k'], minus(tab['k'])]); tl = np.concatenate([tab['l'], minus(tab['l'])]); tc = np.concatenate([tab['c'], tab['c']])
    print('lifts', len(tc), 'empty waves', len(full['K']), len(full['L']), flush=True)

    def linked(p, x, Y):
        C = p['cl'][tc]
        u, v = lifted(Y[:nup], ks[0], full['K'], L), lifted(Y[nup:], ks[1], full['L'], L)
        X = jnp.real(jnp.sum(C * u[ta, tk] * v[tb, tl]))
        A = jnp.zeros((len(full['K']), nk), complex).at[ta, tk].add(C * v[tb, tl])
        Bm = jnp.zeros((len(full['L']), nk), complex).at[tb, tl].add(C * u[ta, tk])
        P, R = A.T @ u, Bm.T @ v
        t2, t3 = jnp.sum(P * P.T), jnp.sum(R * R.T)
        out = (C[:, None, None] * u[ta][:, :, None] * v[tb][:, None, :]).reshape(len(tc), -1)
        W = jnp.zeros((nk * nk, nk * nk), complex).at[tk * nk + tl].add(out)
        t4 = jnp.sum(W * W.T)
        X2 = X * X + jnp.real(-t2 - t3 + t4)
        Y0 = jax.lax.stop_gradient(Y)

        def dets(Z):
            out = 1.0
            for y, y0, k in ((Z[:nup], Y0[:nup], ks[0]), (Z[nup:], Y0[nup:], ks[1])):
                m = lambda y: jnp.concatenate([jnp.ones((y.shape[0], 1)), jnp.cos(y @ k.T), jnp.sin(y @ k.T)], 1)
                out = out * jnp.linalg.det(jnp.linalg.solve(m(y0), m(y)))
            return out

        def F(z):
            Z = z.reshape(n, 2)
            g = dets(Z)
            uu, vv = lifted(Z[:nup], ks[0], full['K'], L), lifted(Z[nup:], ks[1], full['L'], L)
            return jnp.stack([g, pair_motion(p, x, Z) * g, jnp.real(jnp.sum(C * uu[ta, tk] * vv[tb, tl])) * g])

        WT = weights(p, x)
        z0 = Y.ravel()
        H = jnp.zeros(3)
        lam, vec = jnp.linalg.eigh(WT)
        def second(v):
            f1 = lambda z: jax.jvp(F, (z,), (v,))[1]
            return jax.jvp(f1, (z0,), (v,))[1]
        Hs = jax.lax.map(second, vec.T, batch_size=16)
        pm, pm2, cross = lam @ Hs
        return jnp.stack([pair_motion(p, x, Y), pm, X, pm2, cross, X2])

'''
src = src[:i] + new + src[i:]
src = src.replace("return jax.vmap(lambda y: (spin_zero if 'spin0' in params else single)(params, y))(x)", "return jax.lax.map(lambda y: single(params, y), x, batch_size=8)")
mod = {'__name__': 'probe'}; exec(compile(src, 'probe', 'exec'), mod)


def build(n, rs, count):
    return jax.jit(mod['build'](dict(params=dict(N_up=n // 2, N_dn=n // 2, rs=rs), count=count)))


if __name__ == '__main__':
    F, inst = sys.argv[1:3]
    n, rs = int(inst.split('_')[1]), float(inst.split('_')[-1])
    p = {k: v for k, v in np.load(F + '/params.npz').items()}
    f = build(n, rs, p['cl'].size)
    import glob
    z = np.load(sorted(glob.glob(F + '/score1.json.blocks/smp_*.npz'))[0])
    x = jnp.asarray(z['x'][:16])
    t = time.time(); o = np.asarray(f(p, x)); t1 = time.time(); o = np.asarray(f(p, x)); t2 = time.time()
    np.set_printoptions(precision=5, suppress=True, linewidth=160)
    print('compile', round(t1 - t), 's, per sample', (t2 - t1) / 16); print('   pm(state)  pm(operator)  lifts  pm2  cross  lifts2'); print(o)
