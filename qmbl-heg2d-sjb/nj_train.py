# SPDX-License-Identifier: Apache-2.0
"""Train / average / measure / export the neural-Jastrow extension (nj.py) of the extended SJB state, any N_up, N_dn, rs.
Follows research/heg2d-rs50/neural/neural_train.py and average.py (jjoshua2/open-problems, Apache-2.0): SR on the
896 network parameters with the SJB base frozen, per-parameter scaling, a trust radius on the SR length and a cap on
each parameter's step (bounded SR); optional up/down exchange moves in the sampler.

  HEG_INSTANCE=I python nj_train.py train --init final_state.npz --out n1 --iters 24 --chains 24 --samples 128 --readout-iters 6
  HEG_INSTANCE=I python nj_train.py train --init n1_avg.npz --out n2 --iters 24 --chains 32 --samples 256 --burn 10000 --thin 20 \
        --rate 120 --reg .045 --trust .035 --readout-iters 0 --seed 132809
  HEG_INSTANCE=I python nj_train.py average --base final_state.npz --out n2_avg.npz n2_016.npz ... n2_023.npz
  HEG_INSTANCE=I python nj_train.py measure --state n2_avg.npz --seed S --chains 48 --samples 1024 --burn 16000 --thin 30 --out score
  HEG_INSTANCE=I python nj_train.py export --state n2_avg.npz --out params.npz --configs configs.npz
"""
import os, sys, json, time, argparse, platform
import numpy as np
import nj
import heg2d_sjb as e

KEYS = ('uc', 'ec', 'p', 'w', 'bb', 'a')


def load(path, width=64, seed=934073):
    z = np.load(path, allow_pickle=False); u, c, p = [np.asarray(z[k], float).copy() for k in ('uc', 'ec', 'p')]
    if 'w' in z.files: w, bb, a = [np.asarray(z[k], float).copy() for k in ('w', 'bb', 'a')]
    else:
        rng = np.random.default_rng(seed); w = rng.normal(0, .8 / np.sqrt(nj.D), (nj.D, width)); bb = rng.normal(0, .6, width); a = np.zeros(width)
    return u, c, p, w, bb, a, z


def train(g):
    u, c, p, w, bb, a, z = load(g.init, g.width, g.seed); H = len(a); e.check_cusp(u)
    rng = np.random.default_rng(g.seed)
    x = z['ends'][:g.chains].copy() if 'ends' in z.files and len(z['ends']) >= g.chains else rng.random((g.chains, nj.N, 2))
    step = g.step; hist = []; t0 = time.monotonic()
    for i in range(g.iters):
        t = time.monotonic()
        E, O, acc, x, steps = nj.sample(rng.integers(1, 2 ** 31 - 1, g.chains), x, u, c, p, w, bb, a, g.burn if i == 0 else 500,
                                        g.samples, g.thin, step, i == 0, g.swap)
        r = e.stats(E); r.update(iter=i, acceptance=float(acc.mean()), step=float(steps.mean()), seconds=time.monotonic() - t, elapsed=time.monotonic() - t0)
        hist.append(r); print(json.dumps({k: v for k, v in r.items() if k not in ('chain_means', 'block_sem')}), flush=True)
        np.savez(g.out + f'_{i:03d}.npz', uc=u, ec=c, p=p, w=w, bb=bb, a=a, ends=x); json.dump(hist, open(g.out + '.json', 'w'))
        O = O.reshape(-1, (nj.D + 2) * H); O = O - O.mean(axis=0); Y = E.ravel() - E.mean()
        k = H if i < g.readout_iters else (nj.D + 2) * H; O = O[:, :k]
        sd = np.maximum(np.sqrt(np.mean(O * O, axis=0)), .015); Z = O / sd; S = Z.T @ Z / len(Z); f = Z.T @ Y / len(Z)
        d = -np.linalg.solve(S + g.reg * np.eye(k), f) * g.rate * nj.N
        size = float(np.sqrt(max(0, d @ S @ d))); d *= min(1., g.trust / max(size, 1e-15)); d /= sd
        d *= min(1., g.cap / max(np.max(np.abs(d)), 1e-15)); a += d[:H]
        if k > H: bb += d[H:2 * H]; w += d[2 * H:].reshape(nj.D, H)
        step = float(steps.mean()) * np.exp(.25 * (acc.mean() - .5)); print('update', size, 'max', float(np.max(np.abs(d))), flush=True)
    np.savez(g.out + f'_{g.iters:03d}.npz', uc=u, ec=c, p=p, w=w, bb=bb, a=a, ends=x)


def average(g):
    b = np.load(g.base); zs = [np.load(f) for f in g.files]
    out = {k: np.asarray(b[k], float) for k in ('uc', 'ec', 'p')}
    for k in ('w', 'bb', 'a'): out[k] = np.mean([z[k] for z in zs], axis=0)
    out['ends'] = zs[-1]['ends']; np.savez(g.out, **out); print('averaged', len(zs), 'base kept from', g.base)


def measure(g):
    u, c, p, w, bb, a, _ = load(g.state)
    rng = np.random.default_rng(g.seed); seeds = rng.integers(1, 2 ** 31 - 1, g.chains)
    x0 = np.random.default_rng(g.seed + 1).random((g.chains, nj.N, 2)); t0 = time.monotonic()
    E, _, acc, ends, steps = nj.sample(seeds, x0, u, c, p, w, bb, a, g.burn, g.samples, g.thin, g.step, True, g.swap)
    res = {'config': vars(g), 'instance_id': e.INST['instance_id'], 'energy_hartree_per_electron': e.stats(E),
           'acceptance_mean': float(acc.mean()), 'wall_seconds': time.monotonic() - t0, 'hardware': platform.processor()}
    print(json.dumps({k: v for k, v in res['energy_hartree_per_electron'].items() if k not in ('chain_means', 'block_sem')}), flush=True)
    json.dump(res, open(g.out + '.json', 'w'), indent=1); np.savez_compressed(g.out + '.npz', energies=E, ends=ends)


def fdcheck(g):
    u, c, p, w, bb, a, _ = load(g.state); rng = np.random.default_rng(3); worst = 0.
    for t in range(3):
        x = rng.random((nj.N, 2)); E, _ = nj.energy_obs(x, u, c, p, w, bb, a); h = 1e-4; l0 = nj.logamp(x, u, c, p, w, bb, a); lap = 0.; gr = 0.
        for i in range(nj.N):
            for j in range(2):
                o = x[i, j]; x[i, j] = o + h; lp = nj.logamp(x, u, c, p, w, bb, a); x[i, j] = o - h; lm = nj.logamp(x, u, c, p, w, bb, a); x[i, j] = o
                lap += (lp + lm - 2 * l0) / h ** 2; gr += ((lp - lm) / (2 * h)) ** 2
        Efd = -(lap + gr) / (2 * e.L ** 2 * nj.N) + e.potential(x) / (e.L * nj.N)
        worst = max(worst, abs(E - Efd)); print('E analytic', E, 'finite difference', Efd)
    print(json.dumps({'max_abs_dE_fd': worst}))


def export(g):
    """params.npz for state_ext_nj.py (verifier units: bohr) and a logpsi parity check."""
    import subprocess
    u, c, p, w, bb, a, z = load(g.state)
    tmp = g.out + '.base.npz'; np.savez(tmp, uc=u, ec=c, p=p, **({'ends': z['ends']} if 'ends' in z.files else {}))
    here = os.path.dirname(os.path.abspath(__file__))
    subprocess.run([sys.executable, os.path.join(here, 'to_ext.py'), tmp, g.out, g.configs], check=True)
    q = dict(np.load(g.out)); q.update(nn_w=w, nn_b=bb, nn_a=a); np.savez(g.out, **q); os.remove(tmp)
    import jax; jax.config.update('jax_enable_x64', True)
    sys.path.insert(0, here); import state_ext_nj as ST
    x = z['ends'][:24] if 'ends' in z.files else np.random.default_rng(0).random((24, nj.N, 2))
    ref = []
    for y in x:
        s, l = e.logpsi(y, u, c, p); ref.append(l + nj.correction(y, w, bb, a) + 1j * np.pi * (s < 0))
    ref = np.asarray(ref); xx = x.reshape(len(x), -1) * e.L; np.savez(g.configs, x=xx, logpsi=ref)
    fn = ST.build(e.INST); s, l = fn({k: jax.numpy.asarray(v) for k, v in q.items()}, jax.numpy.asarray(xx))
    lp = np.asarray(l) + np.log(np.asarray(s).astype(complex))
    dre = float(np.max(np.abs(lp.real - ref.real))); dph = float(np.max(np.abs(np.angle(np.exp(1j * (lp.imag - ref.imag))))))
    print(json.dumps({'n': len(ref), 'max_abs_dlog_abs': dre, 'max_abs_dphase': dph, 'pass': dre < 1e-6 and dph < 1e-6}))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest='cmd', required=True)
    t = sp.add_parser('train'); t.add_argument('--init', required=True); t.add_argument('--out', required=True)
    for k, v in dict(width=64, seed=934073, iters=24, chains=24, samples=128, thin=20, burn=8000, readout_iters=6, swap=8).items():
        t.add_argument('--' + k.replace('_', '-'), type=int, default=v)
    for k, v in dict(rate=100., reg=.10, trust=.045, cap=.12, step=.0064).items(): t.add_argument('--' + k, type=float, default=v)
    t = sp.add_parser('average'); t.add_argument('--base', required=True); t.add_argument('--out', required=True); t.add_argument('files', nargs='+')
    t = sp.add_parser('measure'); t.add_argument('--state', required=True); t.add_argument('--out', required=True)
    for k, v in dict(seed=1, chains=48, samples=1024, burn=16000, thin=30, swap=8).items(): t.add_argument('--' + k, type=int, default=v)
    t.add_argument('--step', type=float, default=.0064)
    t = sp.add_parser('fdcheck'); t.add_argument('--state', required=True)
    t = sp.add_parser('export'); t.add_argument('--state', required=True); t.add_argument('--out', required=True); t.add_argument('--configs', required=True)
    g = ap.parse_args(); dict(train=train, average=average, measure=measure, fdcheck=fdcheck, export=export)[g.cmd](g)
