# SPDX-License-Identifier: Apache-2.0
"""SR training and VMC measurement for heg2d_sjb (general N_up, N_dn, rs). Generalises the train.py / evaluate.py of
jjoshua2/open-problems research/heg2d-rs50 (Apache-2.0).

  HEG_INSTANCE=inst.json python sjb_vmc.py train --init X.npz --out run/sr --iters 40 ...
  HEG_INSTANCE=inst.json python sjb_vmc.py measure --state final.npz --seed S --chains 64 --samples 1024 --out score
  HEG_INSTANCE=inst.json python sjb_vmc.py average --out final.npz run/sr_012.npz ... (checkpoint averaging)
"""
import os, sys, json, time, argparse, platform
NT = os.environ.get('NUMBA_NUM_THREADS')
import numpy as np
from numba import njit, prange
from numpy.polynomial import Chebyshev, Polynomial
import heg2d_sjb as e

N = e.N; L = e.L
UB = np.zeros((8, 9)); UB[0, :2] = [1, 3]                 # keeps -2 (u1 - 3 u0) / L fixed: u0 -> u0 + d, u1 -> u1 + 3 d
for i in range(7): UB[i + 1, 2:2 + i + 1] = Chebyshev.basis(i, domain=[0, 1]).convert(kind=Polynomial).coef
EB = np.zeros((8, 8))
for i in range(8): EB[i, :i + 1] = Chebyshev.basis(i, domain=[0, 1]).convert(kind=Polynomial).coef


@njit(cache=False)
def derivatives(x, u, c, p):
    y = x.copy(); O = np.zeros(49); D = np.zeros((2, 8, N, 2))
    for i in range(N):
        for j in range(i):
            dx = x[i, 0] - x[j, 0]; dy = x[i, 1] - x[j, 1]; dx -= np.rint(dx); dy -= np.rint(dy); t = 2 * np.sqrt(dx * dx + dy * dy)
            if t >= 1: continue
            s = e.pairs(i, j); eta = e.poly(c[s], t)
            y[i, 0] += eta * dx; y[j, 0] -= eta * dx; y[i, 1] += eta * dy; y[j, 1] -= eta * dy
            for k in range(8):
                O[s * 8 + k] += e.poly(UB[k], t); v = e.poly(EB[k], t)
                D[s, k, i, 0] += v * dx; D[s, k, j, 0] -= v * dx; D[s, k, i, 1] += v * dy; D[s, k, j, 1] -= v * dy
    F = y - x; O[48] = 0.5 * np.sum(F * F)
    for ch in range(2):
        for k in range(8): O[16 + ch * 8 + k] += p[16] * np.sum(F * D[ch, k])
    for k in range(len(e.G)):
        re = 0.; im = 0.; rs = 0.; is_ = 0.
        for i in range(N):
            ph = x[i, 0] * e.G[k, 0] + x[i, 1] * e.G[k, 1]; co = np.cos(ph); si = np.sin(ph)
            re += co; im += si; rs += e.SPIN[i] * co; is_ += e.SPIN[i] * si
        O[32 + e.SH[k]] += re * re + im * im - N; O[40 + e.SH[k]] += rs * rs + is_ * is_ - N
    for s in range(2):
        n = e.NS_[s]; o = e.OFF[s]; nk = e.NK[s]
        if n == 0: continue
        mat = np.ones((n, n)); grad = np.zeros((n, n, 2))
        for i in range(n):
            for k in range(nk):
                ph = y[o + i, 0] * e.KS[s, k, 0] + y[o + i, 1] * e.KS[s, k, 1]; co = np.cos(ph); si = np.sin(ph)
                mat[i, k + 1] = co; mat[i, k + 1 + nk] = si
                for a_ in range(2): grad[i, k + 1, a_] = -si * e.KS[s, k, a_]; grad[i, k + 1 + nk, a_] = co * e.KS[s, k, a_]
        inv = np.linalg.inv(mat)
        for i in range(n):
            for a_ in range(2):
                gg = 0.
                for j in range(n): gg += inv[j, i] * grad[i, j, a_]
                for ch in range(2):
                    for k in range(8): O[16 + ch * 8 + k] += gg * D[ch, k, o + i, a_]
    return O


@njit(cache=False, parallel=True)
def sample(seeds, starts, u, c, p, burn, n, thin, step, want_obs):
    nc = len(seeds); E = np.empty((nc, n)); T = np.empty((nc, n)); Gk = np.empty((nc, n))
    obs = np.empty((nc, n if want_obs else 1, 49)); acc = np.zeros(nc); ends = starts.copy(); moves = np.empty(nc)
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); _, l = e.logpsi(x, u, c, p); accepted = 0; ab = 0; delta = step
        for k in range(burn + n * thin):
            z = (x + np.random.normal(0., delta, (N, 2))) % 1.; _, l1 = e.logpsi(z, u, c, p)
            if np.log(np.random.random()) < 2 * (l1 - l):
                x = z; l = l1
                if k < burn: ab += 1
                else: accepted += 1
            if k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.18 * (ab / 200 - .50)); ab = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; t, gk = e.kinetic(x, u, c, p); v = e.potential(x) / (L * N)
                E[ch, j] = t + v; T[ch, j] = t; Gk[ch, j] = gk
                if want_obs: obs[ch, j] = derivatives(x, u, c, p)
        acc[ch] = accepted / (n * thin); ends[ch] = x; moves[ch] = delta
    return E, T, Gk, obs, acc, ends, moves


def direction(energies, obs, reg, trust, rate):
    En = energies.ravel(); O = obs.reshape(-1, 49); O = O - O.mean(0); En = En - En.mean()
    sd = np.sqrt(np.mean(O * O, 0)); live = sd > 1e-12; Z = O[:, live] / sd[live]
    S = Z.T @ Z / len(Z); f = Z.T @ En / len(Z)
    dl = -np.linalg.solve(S + reg * np.eye(len(f)), f) * rate * N
    size = np.sqrt(max(0, dl @ S @ dl)); dl *= min(1., trust / max(size, 1e-15))
    d = np.zeros(49); d[live] = dl / sd[live]; return d, float(size)


def load(path):
    z = np.load(path, allow_pickle=False)
    if 'uc' in z.files: return [np.asarray(z[k], dtype=np.float64).copy() for k in ('uc', 'ec', 'p')], z
    return list(e.from_patunz(z)), z


def train(a):
    (u, c, p), z = load(a.init); e.check_cusp(u)
    rng = np.random.default_rng(a.seed)
    ends = z['ends'][:a.chains].copy() if 'ends' in z.files and len(z['ends']) >= a.chains else rng.random((a.chains, N, 2))
    step = a.step; hist = []; t0 = time.monotonic()
    for it in range(a.iters):
        seeds = rng.integers(1, 2 ** 31 - 1, a.chains)
        E, T, Gk, O, acc, ends, moves = sample(seeds, ends, u, c, p, a.burn0 if it == 0 else a.burn, a.samples, a.thin, step, True)
        step = float(np.mean(moves))
        rep = e.stats(E); rep.update(iter=it, acc=float(acc.mean()), step=step, total=time.monotonic() - t0)
        hist.append(rep); print(json.dumps({k: v for k, v in rep.items() if k not in ('chain_means', 'block_sem')}), flush=True)
        np.savez(f'{a.out}_{it:03d}.npz', uc=u, ec=c, p=p, ends=ends, energies=E)
        json.dump(hist, open(a.out + '.json', 'w'))
        d, size = direction(E, O, a.reg, a.trust, a.rate)
        if a.freeze_ext: d[40:] = 0.
        u += d[:16].reshape(2, 8) @ UB; c += d[16:32].reshape(2, 8) @ EB; p += d[32:]
    e.check_cusp(u)


def measure(a):
    (u, c, p), _ = load(a.state); e.check_cusp(u)
    rng = np.random.default_rng(a.seed); seeds = rng.integers(1, 2 ** 31 - 1, a.chains)
    starts = np.random.default_rng(a.seed + 1).random((a.chains, N, 2))
    t0 = time.monotonic(); E, T, Gk, _, acc, ends, moves = sample(seeds, starts, u, c, p, a.burn, a.samples, a.thin, a.step, False)
    res = {'config': vars(a), 'instance_id': e.INST['instance_id'], 'energy_hartree_per_electron': e.stats(E),
           'kinetic_laplacian': e.stats(T), 'kinetic_gradient': e.stats(Gk), 'kinetic_difference': e.stats(T - Gk),
           'variance_total_per_electron': float(E.var(ddof=1) * N), 'acceptance_mean': float(acc.mean()),
           'step_mean': float(moves.mean()), 'wall_seconds': time.monotonic() - t0, 'hardware': platform.processor()}
    print(json.dumps({k: v for k, v in res['energy_hartree_per_electron'].items() if k != 'chain_means'}), flush=True)
    json.dump(res, open(a.out + '.json', 'w'), indent=1)
    np.savez_compressed(a.out + '.npz', energies=E, ends=ends, acceptance=acc)


def average(a):
    zs = [np.load(f) for f in a.files]
    out = {k: np.mean([z[k] for z in zs], axis=0) for k in ('uc', 'ec', 'p')}
    out['ends'] = zs[-1]['ends']; np.savez(a.out, **out); print('averaged', len(zs))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest='cmd', required=True)
    t = sp.add_parser('train'); t.add_argument('--init', required=True); t.add_argument('--out', required=True)
    t.add_argument('--iters', type=int, default=20); t.add_argument('--chains', type=int, default=32)
    t.add_argument('--samples', type=int, default=256); t.add_argument('--thin', type=int, default=16)
    t.add_argument('--burn', type=int, default=800); t.add_argument('--burn0', type=int, default=5000)
    t.add_argument('--step', type=float, default=.01); t.add_argument('--seed', type=int, default=1)
    t.add_argument('--reg', type=float, default=.01); t.add_argument('--trust', type=float, default=.08)
    t.add_argument('--rate', type=float, default=50.); t.add_argument('--freeze-ext', action='store_true')
    m = sp.add_parser('measure'); m.add_argument('--state', required=True); m.add_argument('--seed', type=int, default=1)
    m.add_argument('--chains', type=int, default=64); m.add_argument('--samples', type=int, default=1024)
    m.add_argument('--burn', type=int, default=16000); m.add_argument('--thin', type=int, default=30)
    m.add_argument('--step', type=float, default=.01); m.add_argument('--out', required=True)
    v = sp.add_parser('average'); v.add_argument('--out', required=True); v.add_argument('files', nargs='+')
    a = ap.parse_args(); {'train': train, 'measure': measure, 'average': average}[a.cmd](a)
