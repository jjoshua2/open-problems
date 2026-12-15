# SPDX-License-Identifier: Apache-2.0
"""Joint SR of the SJB base (49 parameters, incl. the 8 spin plane-wave coefficients) and the neural Jastrow (nj.py),
and a paired (reweighted) energy comparison of two states on the same samples.

Ideas from jjoshua2/open-problems research/heg2d-rs50/neural (joint fit with cross-covariances and per-block step limits;
refit of the spin-density coefficients; paired evaluation), generalised to any N_up, N_dn, rs.

  HEG_INSTANCE=I python nj_joint.py train --init nj_state.npz --out j --iters 16 --chains 32 --samples 256
  HEG_INSTANCE=I python nj_joint.py average --out j_avg.npz j_008.npz ... j_015.npz
  HEG_INSTANCE=I python nj_joint.py paired --a nj_state.npz --b j_avg.npz --seed S --chains 32 --samples 1024 --out pair
"""
import sys, json, time, argparse
import numpy as np
from numba import njit, prange
import nj
import heg2d_sjb as e
import sjb_vmc as sv

NB = 49


@njit(cache=False, parallel=True)
def sample_joint(seeds, starts, u, c, p, w, bb, a, burn, n, thin, step, adapt, swap_every):
    H = len(a); nc = len(seeds); E = np.empty((nc, n)); O = np.empty((nc, n, (nj.D + 2) * H)); OB = np.empty((nc, n, NB))
    acc = np.empty(nc); ends = starts.copy(); steps = np.empty(nc)
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = nj.logamp(x, u, c, p, w, bb, a); ok = 0; burnok = 0; delta = step
        for k in range(burn + n * thin):
            if swap_every > 0 and e.NU > 0 and e.ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(e.NU); idn = e.NU + np.random.randint(e.ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = nj.logamp(y, u, c, p, w, bb, a)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (e.N, 2))) % 1.; l1 = nj.logamp(y, u, c, p, w, bb, a)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
                    else: ok += 1
            if adapt and k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin; E[ch, j], O[ch, j] = nj.energy_obs(x, u, c, p, w, bb, a); OB[ch, j] = sv.derivatives(x, u, c, p)
        ends[ch] = x; acc[ch] = ok / (n * thin); steps[ch] = delta
    return E, O, OB, acc, ends, steps


@njit(cache=False, parallel=True)
def sample_paired(seeds, starts, A, B, burn, n, thin, step, swap_every):
    """Sample |psi_A|^2; at each stored point return E_A, E_B and log|psi_B/psi_A|."""
    uA, cA, pA, wA, bA, aA = A; uB, cB, pB, wB, bB, aB = B
    nc = len(seeds); EA = np.empty((nc, n)); EB = np.empty((nc, n)); LW = np.empty((nc, n))
    for ch in prange(nc):
        np.random.seed(seeds[ch]); x = starts[ch].copy(); l = nj.logamp(x, uA, cA, pA, wA, bA, aA); delta = step; burnok = 0
        for k in range(burn + n * thin):
            if swap_every > 0 and e.NU > 0 and e.ND > 0 and (k + 1) % swap_every == 0:
                y = x.copy(); iu = np.random.randint(e.NU); idn = e.NU + np.random.randint(e.ND)
                y[iu] = x[idn]; y[idn] = x[iu]; l1 = nj.logamp(y, uA, cA, pA, wA, bA, aA)
                if np.log(np.random.random()) < 2 * (l1 - l): x = y; l = l1
            else:
                y = (x + np.random.normal(0., delta, (e.N, 2))) % 1.; l1 = nj.logamp(y, uA, cA, pA, wA, bA, aA)
                if np.log(np.random.random()) < 2 * (l1 - l):
                    x = y; l = l1
                    if k < burn: burnok += 1
            if k < burn and (k + 1) % 200 == 0:
                delta *= np.exp(.25 * (burnok / 200 - .5)); burnok = 0
            if k >= burn and (k - burn) % thin == 0:
                j = (k - burn) // thin
                EA[ch, j], _ = nj.energy_obs(x, uA, cA, pA, wA, bA, aA); EB[ch, j], _ = nj.energy_obs(x, uB, cB, pB, wB, bB, aB)
                LW[ch, j] = 2 * (nj.logamp(x, uB, cB, pB, wB, bB, aB) - l)
    return EA, EB, LW


def load(path):
    z = np.load(path); return tuple(np.asarray(z[k], float).copy() for k in ('uc', 'ec', 'p', 'w', 'bb', 'a')), z


def train(g):
    (u, c, p, w, bb, a), z = load(g.init); H = len(a); e.check_cusp(u); rng = np.random.default_rng(g.seed)
    x = z['ends'][:g.chains].copy() if 'ends' in z.files and len(z['ends']) >= g.chains else rng.random((g.chains, e.N, 2))
    step = .0064; hist = []; t0 = time.monotonic()
    mask = np.ones(NB, bool)
    if g.base == 'spin': mask[:] = False; mask[40:48] = True
    elif g.base == 'pw': mask[:] = False; mask[32:49] = True
    elif g.base == 'none': mask[:] = False
    for i in range(g.iters):
        E, O, OB, acc, x, steps = sample_joint(rng.integers(1, 2 ** 31 - 1, g.chains), x, u, c, p, w, bb, a, g.burn if i == 0 else 500,
                                               g.samples, g.thin, step, i == 0, g.swap)
        r = e.stats(E); r.update(iter=i, acceptance=float(acc.mean()), elapsed=time.monotonic() - t0); hist.append(r)
        print(json.dumps({k: v for k, v in r.items() if k not in ('chain_means', 'block_sem')}), flush=True)
        np.savez(g.out + f'_{i:03d}.npz', uc=u, ec=c, p=p, w=w, bb=bb, a=a, ends=x); json.dump(hist, open(g.out + '.json', 'w'))
        ob = OB.reshape(-1, NB)[:, mask]; on = O.reshape(-1, (nj.D + 2) * H) if g.neural else np.zeros((ob.shape[0], 0))
        M = np.hstack([ob, on]); M = M - M.mean(0); Y = E.ravel() - E.mean(); nb = ob.shape[1]
        sd = np.sqrt(np.mean(M * M, 0)); floor = np.full(M.shape[1], .015); floor[:nb] = 1e-12
        live = sd > 1e-12; sd = np.maximum(sd, floor); Z = M[:, live] / sd[live]
        S = Z.T @ Z / len(Z); f = Z.T @ Y / len(Z)
        dl = -np.linalg.solve(S + g.reg * np.eye(len(f)), f) * g.rate * e.N
        size = float(np.sqrt(max(0, dl @ S @ dl))); dl *= min(1., g.trust / max(size, 1e-15))
        d = np.zeros(M.shape[1]); d[live] = dl / sd[live]
        db = np.zeros(NB); db[mask] = d[:nb]; dn = d[nb:]
        if len(dn): dn *= min(1., g.cap / max(np.max(np.abs(dn)), 1e-15))
        u += db[:16].reshape(2, 8) @ sv.UB; c += db[16:32].reshape(2, 8) @ sv.EB; p += db[32:]
        if len(dn): a += dn[:H]; bb += dn[H:2 * H]; w += dn[2 * H:].reshape(nj.D, H)
        step = float(steps.mean()) * np.exp(.25 * (acc.mean() - .5)); print('update', size, flush=True)
    e.check_cusp(u); np.savez(g.out + f'_{g.iters:03d}.npz', uc=u, ec=c, p=p, w=w, bb=bb, a=a, ends=x)


def average(g):
    zs = [np.load(f) for f in g.files]; out = {k: np.mean([z[k] for z in zs], axis=0) for k in ('uc', 'ec', 'p', 'w', 'bb', 'a')}
    out['ends'] = zs[-1]['ends']; np.savez(g.out, **out); print('averaged', len(zs))


def paired(g):
    A, za = load(g.a); B, _ = load(g.b); rng = np.random.default_rng(g.seed)
    x0 = za['ends'][:g.chains].copy() if 'ends' in za.files and len(za['ends']) >= g.chains else rng.random((g.chains, e.N, 2))
    t0 = time.monotonic()
    EA, EB, LW = sample_paired(rng.integers(1, 2 ** 31 - 1, g.chains), x0, A, B, g.burn, g.samples, g.thin, .0064, g.swap)
    lw = LW - LW.max(); W = np.exp(lw)
    def est(idx):
        w_ = W[idx].ravel(); return np.sum(w_ * EB[idx].ravel()) / np.sum(w_) - EA[idx].mean()
    nc = len(EA); full = est(np.arange(nc)); jk = np.array([est(np.delete(np.arange(nc), k)) for k in range(nc)])
    sig = np.sqrt((nc - 1) / nc * np.sum((jk - jk.mean()) ** 2))
    ess = W.sum() ** 2 / (W ** 2).sum() / W.size
    res = dict(a=g.a, b=g.b, seed=g.seed, delta_uHa=full * 1e6, sigma_uHa=sig * 1e6, EA=float(EA.mean()), ess_fraction=float(ess),
               n=int(EA.size), seconds=time.monotonic() - t0)
    print(json.dumps(res)); json.dump(res, open(g.out + '.json', 'w'), indent=1)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest='cmd', required=True)
    t = sp.add_parser('train'); t.add_argument('--init', required=True); t.add_argument('--out', required=True)
    for k, v in dict(seed=55117, iters=16, chains=32, samples=256, thin=20, burn=4000, swap=8, neural=1).items(): t.add_argument('--' + k, type=int, default=v)
    for k, v in dict(rate=120., reg=.045, trust=.035, cap=.12).items(): t.add_argument('--' + k, type=float, default=v)
    t.add_argument('--base', default='all', choices=['all', 'spin', 'pw', 'none'])
    t = sp.add_parser('average'); t.add_argument('--out', required=True); t.add_argument('files', nargs='+')
    t = sp.add_parser('paired'); t.add_argument('--a', required=True); t.add_argument('--b', required=True); t.add_argument('--out', required=True)
    for k, v in dict(seed=1, chains=32, samples=640, thin=54, burn=8000, swap=2).items(): t.add_argument('--' + k, type=int, default=v)
    g = ap.parse_args(); dict(train=train, average=average, paired=paired)[g.cmd](g)
