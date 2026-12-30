"""usage: vmc.py OUT --layers 1 --keys all|classic --iters N --tau T ... ; resumes from OUT.npz"""

import os

os.environ.setdefault(
    'XLA_FLAGS', '--xla_force_host_platform_device_count=%s --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1' % os.environ.get('NDEV', '4')
)
import sys, time, json, argparse, numpy as np, jax, jax.numpy as jnp, scipy.linalg as sl
from model import *

try:
    from engine import Engine
except Exception as e:  # no compiler, or a processor without AVX-512
    print('no compiled engine:', e)
    Engine = None

ND = jax.local_device_count()
f32 = lambda v: v.astype(np.float32)


def flat(p, keys):
    return np.concatenate([np.asarray(p[k]).ravel() for k in keys])


def unflat(v, p, keys):
    q = dict(p)
    o = 0
    for k in keys:
        s = np.shape(p[k])
        n = int(np.prod(s))
        q[k] = np.asarray(v[o : o + n]).reshape(s)
        o += n
    return q


class Runner:
    """Moves, energies and derivatives of the walkers. With an engine (engine.py, compiled, about 7 times faster) the JAX functions stay unused"""

    def __init__(s, cfg, keys, engine=None):
        cap2 = 25 * (5 / cfg.rs) ** 1.55
        s.c = cfg
        s.eng = engine
        s.cap2 = cap2
        s.m = Model(cfg)
        s.keys = keys
        L = cfg.L * cfg.rs
        m = s.m
        m4 = Model(cfg, jnp.float32)
        s.f32 = lambda t: jax.tree.map(lambda a: jnp.asarray(a, jnp.float32), t)
        vg = jax.value_and_grad(lambda x, p: m4.logpsi(p, x)[1])

        def lim(v, tau):
            v2 = jnp.sum(v * v)
            return v / jnp.sqrt(1 + v2 / cap2)  # cap on the whole vector: near a node every component is large

        def chain(p, x, key, tau, nst):
            la, g = vg(x, p)

            def step(st, k):
                x, la, g = st
                k1, k2 = jax.random.split(k)
                f = lim(g, tau)
                y = x + tau * f + jnp.sqrt(tau) * jax.random.normal(k1, x.shape, x.dtype)
                lb, h = vg(y, p)
                b = lim(h, tau)
                lq = (-jnp.sum((x - y - tau * b) ** 2) + jnp.sum((y - x - tau * f) ** 2)) / (2 * tau)
                a = jnp.log(jax.random.uniform(k2, dtype=x.dtype)) < 2 * (lb - la) + lq
                pick = lambda u, v: jnp.where(a, u, v)
                return (pick(y, x), pick(lb, la), pick(h, g)), a

            (x, la, g), a = jax.lax.scan(step, (x, la, g), jax.random.split(key, nst))
            return x - L * jnp.floor(x / L), jnp.mean(a)

        s.move = jax.pmap(
            lambda p, x, k, tau, nst: jax.lax.map(lambda t: chain(p, t[0], t[1], tau, nst), (x, k)),
            in_axes=(None, 0, 0, None, None),
            static_broadcasted_argnums=4,
        )
        ef = eloc_fn(m)
        s.el = jax.pmap(lambda p, x: jax.lax.map(lambda y: ef(p, y), x), in_axes=(None, 0))
        with jax.enable_x64(False):  # the same in single precision for training: off by 2e-7 Ha, 1.5 times faster
            e4 = eloc_fn(Model(cfg, jnp.float32))
        s.el4 = jax.pmap(lambda p, x: jax.lax.map(lambda y: e4(p, y), x), in_axes=(None, 0))

        def og(p, x):
            g = jax.grad(lambda q: m4.logpsi({**p, **q}, x)[1])({k: p[k] for k in keys})
            return jnp.concatenate([g[k].ravel() for k in keys])

        s.og_ = jax.pmap(lambda p, x: jax.lax.map(lambda y: og(p, y), x), in_axes=(None, 0))
        s.lp_ = jax.pmap(lambda p, x: jax.lax.map(lambda y: m.logpsi(p, y)[1], x), in_axes=(None, 0))

    def sh(s, x):
        return x.reshape(ND, -1, *x.shape[1:])

    def sample(s, p, x, key, tau, nst):
        if s.eng:
            return s.eng.sample(p, x, tau, nst, s.cap2, int(jax.random.bits(key, dtype=jnp.uint32)))
        k = jax.random.split(key, len(x))
        y, a = s.move(s.f32(p), s.sh(jnp.asarray(x, jnp.float32)), s.sh(k), jnp.float32(tau), nst)
        return np.asarray(y, dtype=np.float64).reshape(x.shape), float(np.mean(a))

    def og(s, p, x):
        """derivatives of log|psi| over the numbers in s.keys, per walker, in single precision"""
        if s.eng:
            return s.eng.numbers(p, x, s.keys)
        n = int(np.ceil(len(x) / ND) * ND)
        y = np.concatenate([x] * ND)[:n]
        return np.array(s.og_(s.f32(p), s.sh(jnp.asarray(y, jnp.float32)))).reshape(n, -1)[: len(x)]

    def lp(s, p, x):
        return s.eng.value(p, x) if s.eng else np.asarray(s.lp_(p, s.sh(x))).ravel()

    def energy(s, p, x, single=False):
        if s.eng:
            return s.eng.energy(p, x)[0]
        if single:
            with jax.enable_x64(False):
                e, l = s.el4({k: np.asarray(v, np.float32) for k, v in p.items()}, s.sh(np.asarray(x, np.float32)))
            return np.asarray(e, np.float64).ravel()
        e, l = s.el(p, s.sh(x))
        return np.asarray(e).ravel()


FIXED = 'site', 'lattice', 'mix', 'extra', 'wave_down'  # of a crystal (crystal.py): not trained


def start_walkers(c, nw, seed):
    r = np.random.default_rng(seed)
    k = int(np.ceil(np.sqrt(c.n)))
    g = np.stack(np.meshgrid(range(k), range(k)), -1).reshape(-1, 2)
    out = []
    for _ in range(nw):
        q = g[r.permutation(len(g))[: c.n]]
        out.append(((q + 0.5 + 0.15 * r.normal(size=(c.n, 2))) * c.L / k % c.L * c.rs).ravel())
    return np.array(out)


BAD5 = 0.87  # Ha, total: a walker this far from the median local energy sits in a spurious pocket (normal spread .05) at rs 5; scaled by esc()
esc = lambda c: (5 / c.rs) ** 1.6


def bad_(c):
    return BAD5 * esc(c)


def crowded_starts(c, nw, rng):
    """uniform random starts (what the verifier uses); in half of them 2 to 5 electrons are moved next to a random point"""
    L = c.L * c.rs
    x = rng.uniform(size=(nw, c.n, 2)) * L
    for i in range(0, nw, 2):
        m = rng.integers(2, 6)
        j = rng.permutation(c.n)[:m]
        x[i, j] = rng.uniform(size=2) * L + rng.normal(size=(m, 2)) * c.rs * 0.6
    return x.reshape(nw, -1) % L


class Pool:
    """walkers restarted from crowded positions; only the ones that stay trapped enter the update, pushed down"""

    def __init__(s, R, n, seed):
        s.R = R
        s.n = n
        s.r = np.random.default_rng(seed)
        s.x = crowded_starts(R.c, n, s.r)
        s.age = np.zeros(n, int)
        s.k = jax.random.PRNGKey(seed)
        s.bad = np.zeros(n, bool)

    def step(s, p, mc, med):
        new = s.age == 0

        def mv(x, t, n):
            s.k, k = jax.random.split(s.k)
            return s.R.sample(p, x, k, t, n)[0]

        if new.any():
            y = s.x.copy()
            for t in np.array([0.02, 0.1, 0.4]) * mc:
                y = mv(y, t, 12)
            s.x = np.where(new[:, None], y, s.x)
        s.x = mv(s.x, mc, 12)
        s.age += 1
        e = s.R.energy(p, s.x)
        s.bad = (abs(e - med) > bad_(s.R.c)) & (s.age > 4)
        out = s.x[s.bad].copy()
        re = (~s.bad) & (s.age >= 8)
        fr = crowded_starts(s.R.c, s.n, s.r)
        s.x[re] = fr[re]
        s.age[re] = 0
        return out


def save(f, **k):
    np.savez(f + '.tmp.npz', **k)
    os.replace(f + '.tmp.npz', f)


def classic_keys(c):
    return ['u', 'pw', 'pwb', 'eta0']


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--cfg', default='{}')
    ap.add_argument('--keys', default='all')
    ap.add_argument('--init')
    ap.add_argument('--iters', type=int, default=100)
    ap.add_argument('--nw', type=int, default=2048)
    ap.add_argument('--nst', type=int, default=12)
    ap.add_argument('--dtau', type=float, default=1.0)
    ap.add_argument('--lam', type=float, default=1e-3)
    ap.add_argument('--mu', type=float, default=0.9)
    ap.add_argument('--clip', type=float, default=0.3)
    ap.add_argument('--floor', type=float, default=0.05)
    ap.add_argument('--useavg', type=int, default=1)
    ap.add_argument('--ema', type=float, default=0.95)
    ap.add_argument('--lam0', type=float, default=0.1)
    ap.add_argument('--newscale', type=float, default=0.05)
    ap.add_argument('--pool', type=int, default=0)
    ap.add_argument('--push', type=float, default=2.0)
    ap.add_argument('--mc', type=float, default=0.6)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--burn', type=int, default=200)
    ap.add_argument('--tmax', type=float, default=540)
    ap.add_argument('--decay', type=float, default=1e9)
    ap.add_argument('--pair', default='')
    ap.add_argument('--lifts', type=int, default=0, help='classes of opposite-spin pair lifts (state.lift_table)')
    ap.add_argument('--law', type=int, default=0, help='all lifts of pairs at once by a law of 12 numbers (state.law), for large cells')
    ap.add_argument('--spinwaves', type=int, default=1, help='waves of the spin density, next to those of the density')
    ap.add_argument('--engine', type=int, default=1, help='the compiled engine; 0: JAX')
    ap.add_argument('--newton', type=float, default=0.3, help='damping of the Newton step of the lifts')
    a = ap.parse_args()
    a.shrink = 1.0
    T0 = time.time()
    f = a.out + '.npz'
    kw = json.loads(a.cfg)
    st = dict(np.load(f, allow_pickle=True)) if os.path.exists(f) else None
    if st is not None:
        kw = json.loads(str(st['cfg']))
    c = make_cfg(**kw)
    p = init_params(c, a.seed, pair=a.pair, lifts=a.lifts, spinwaves=bool(a.spinwaves), law_=bool(a.law))
    if st is not None:
        p = {k[2:]: v for k, v in st.items() if k.startswith('p_')}
    elif a.init:
        q = np.load(a.init, allow_pickle=True)
        p.update({k: q['p_' + k] for k in ('gk', *FIXED) if 'p_' + k in q})  # a crystal
        for k in p:
            if 'p_' + k in q and q['p_' + k].shape == p[k].shape:
                p[k] = q['p_' + k]
            else:
                print('new', k, end=' ')
                if k[:2] in ('uh', 'cv'):
                    p[k] = p[k] * a.newscale
    keys = classic_keys(c) if a.keys == 'classic' else sorted(set(p) - set(FIXED))
    R = Runner(c, keys, Engine(c, p) if a.engine and Engine else None)
    # A lift of low energy relaxes over 1 / (time step x energy) steps of stochastic reconfiguration, far too slowly. It takes a damped Newton step instead,
    # with the free electrons' lift energy as the curvature
    curv = np.zeros(flat(p, keys).size)
    if 'cl' in p:
        o = sum(np.size(p[k]) for k in keys[: keys.index('cl')])
        curv[o : o + p['cl'].size] = lift_table(c.nup, c.n - c.nup, p['cl'].size)['lab'][:, 0] * (2 * np.pi / c.L) ** 2 / (2 * c.rs**2)
    it0 = 0
    key = jax.random.PRNGKey(a.seed + 1)
    prev = np.zeros(flat(p, keys).size)
    sc = None
    mc = a.mc * (c.rs / 5) ** 1.55
    avg = flat(p, keys)
    if st is not None and st['prev'].size == prev.size:
        x = st['x']
        it0 = int(st['it'])
        key = jnp.asarray(st['key'])
        prev = st['prev']
        mc = float(st['mc'])
        avg = st['avg']
    else:
        x = np.load(a.init, allow_pickle=True)['x'] if a.init else start_walkers(c, a.nw, a.seed)
        if len(x) < a.nw:
            x = np.concatenate([x] * int(np.ceil(a.nw / len(x))))[: a.nw]
        if a.init and a.useavg:
            q = np.load(a.init, allow_pickle=True)
            kk = [str(k) for k in q['keys']]
            if kk == keys:
                p = unflat(q['avg'], p, keys)
                avg = flat(p, keys)
                print('start from average')
        for i in range(a.burn // 20):
            key, k = jax.random.split(key)
            x, ac = R.sample(p, x, k, mc, 20)
            mc *= np.exp(ac - 0.65)
        print('burn acc', ac, 'tau', mc, 't', time.time() - T0, flush=True)

    def ck(it):
        save(
            f,
            cfg=json.dumps(kw),
            x=x,
            it=it,
            key=np.asarray(key),
            prev=prev,
            mc=mc,
            avg=avg,
            keys=np.array(keys),
            **{'p_' + k: np.asarray(v) for k, v in p.items()},
        )

    tck = time.time()
    good = None
    nrev = 0
    lam = a.lam0
    pool = Pool(R, a.pool, a.seed + 99) if a.pool else None
    xb = x[:0]
    stuck = None  # walkers far off at the last step
    for it in range(it0, a.iters):
        key, k = jax.random.split(key)
        x, ac = R.sample(p, x, k, mc, a.nst)
        mc *= np.exp(0.3 * (ac - 0.65))
        t1 = time.time()
        e = R.energy(p, x, single=True)
        t2 = time.time()
        O = R.og(p, x)
        t3 = time.time()
        med = np.median(e)
        w = 5 * np.mean(np.clip(abs(e - med), 0, 0.3 * esc(c)))
        ok = abs(e - med) < bad_(c)
        eok = e[ok]
        ec = np.clip(e, med - w, med + w)
        if pool is not None:
            ec = np.where(ok, ec, med + (a.push * esc(c)))
        else:  # far off twice in a row: a spurious pocket, to be left. Far off only now: a close pair or a zero, where the energy must keep its sign
            ec = np.where(ok | ~stuck, ec, med + w) if stuck is not None else ec
            stuck = ~ok
        N = len(e)
        if pool is not None:
            xb = pool.step(p, mc, med)
        if good is not None and eok.std() > 1.6 * good[3]:
            p, x, prev, _ = good
            prev = 0 * prev
            a.dtau *= 0.7
            print('revert, dtau', (a.dtau / esc(c)), 'sd', ec.std(), flush=True)
            good = (p, x, prev, ec.std() if nrev > 3 else good[3])
            nrev += 1
            continue
        good = (p, x, prev, eok.std())
        nrev = 0
        Om = O.mean(0)
        O -= Om
        if len(xb):
            O = np.concatenate([O, R.og(p, xb) - Om])
            ec = np.concatenate([ec, np.full(len(xb), med + (a.push * esc(c)))])
        sd = np.sqrt(np.einsum('ij,ij->j', O, O).astype(float) / len(O) + a.floor**2)
        sc = sd if sc is None else np.maximum(0.9 * sc + 0.1 * sd, sd)
        O *= (1 / (sc * np.sqrt(N))).astype(np.float32)
        ep = -(ec - ec[:N][ok].mean()) / np.sqrt(N)
        y = a.mu * prev * sc
        Tm = (O @ O.T).astype(float)  # the damping lam is far above the rounding of single precision
        v = flat(p, keys)
        l0 = R.lp(p, x)
        for tr in range(8):  # accept a step only if log psi really moves as the linear model says
            M = Tm.copy()
            M[np.diag_indices(len(M))] += lam
            M = sl.cho_factor(M, lower=True, overwrite_a=True, check_finite=False)
            d = O.T @ f32(sl.cho_solve(M, ep - O @ f32(y))) + y
            lr = a.shrink * (a.dtau / esc(c)) / (1 + it / a.decay)
            d = d * np.maximum(1, np.where(curv > 0, a.newton / (lr * np.maximum(curv, 1e-30)), 0))
            Od = (O @ f32(d))[:N].astype(float)
            nm = lr * np.linalg.norm(Od)
            lr *= min(1, a.clip / nm)
            q = unflat(v + lr * d / sc, p, keys)
            l = (R.lp(q, x) - l0)[ok]
            l = l - np.median(l)
            act = float(np.sqrt(np.mean(np.clip(l, -8 * np.median(abs(l)), 8 * np.median(abs(l))) ** 2)))
            u_ = Od[ok] * np.sqrt(N)
            pr = lr * float(u_.std())
            if act < 1.4 * pr and np.percentile(abs(l), 99) < 5 * pr:
                break
            if tr == 7:
                q = p
                act = 0.0
                break
            if lam < 0.5:
                lam *= 3
            else:
                a.shrink *= 0.5
            y = y * 0.5
        if tr == 0:
            a.shrink = min(1, a.shrink * 1.3)
            lam = max(a.lam, lam * 0.8)
        prev = np.where(curv > 0, 0, d / sc)  # no momentum for the lifts, whose steps are full size already
        p = q
        v = flat(p, keys)
        avg = a.ema * avg + (1 - a.ema) * v
        print(
            f'{it} E {eok.mean()/c.n*1e6:.1f} +- {eok.std()/np.sqrt(N)/c.n*1e6:.1f} bad {(~ok).sum()} pool {len(xb)}/{0 if pool is None else (pool.age>4).sum()+len(xb)*0} sd {eok.std():.4f} acc {ac:.2f} mc {mc:.3f} nm {pr:.3f}/{act:.3f} mx {max(abs(p[k]).max() for k in keys if k[0] in 'Wcu' and k!='u'):.2f} lam {lam:.1e} s {a.shrink:.2f} t {time.time()-T0:.0f} ({t2-t1:.1f},{t3-t2:.1f},{time.time()-t3:.1f})',
            flush=True,
        )
        if time.time() - tck > 120:
            ck(it + 1)
            tck = time.time()
        if time.time() - T0 > a.tmax:
            it += 1
            break
    else:
        it = a.iters
    ck(it)
