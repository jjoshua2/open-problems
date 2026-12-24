"""python grow.py STATE.npz OUT.npz [--order POWERS [--span X] [--first R]] [--round] [--centre]: new numbers for a trained state, all of them zero, so that the state stays the same function.
--order  the numbers of the moves may depend on how well the electrons around each electron fit the lattice, up to this power (`D`; `span` in units of rs says how far around, 0: the whole cell)
--round  one more round at the end
--centre the powers count from the mean order of the walkers of this state (after carry.py, or when training has changed the order)
All new numbers enter log psi to first order, so training can start from zeros. Not zero are the means h, q and `mid`, which are measured, and the limits `top`, copied from the last round.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import argparse
from math import comb

from train import *


def powers(p, r, k):
    """D of round r with k rows, the new ones zero"""
    D = p[f'D{r}']
    return np.concatenate([D, np.zeros((max(k - len(D), 0), D.shape[1]))])


def with_order(E, p, x, k, span, first=0, scale=0.1):
    """numbers of the moves that depend on the order"""
    p = complete(p)
    old = any(len(p[f'D{r}']) for r in range(E.rounds))
    p = {**p, **{f'D{r}': powers(p, r, k) for r in range(first, E.rounds)}}
    if old:
        return p
    p = {**p, 'span': np.array(float(span))}
    mean = Engine(E.instance, p).order(p, x)[0]
    return {**p, 'mid': np.stack([mean, np.full(len(mean), scale)], 1)}


def with_round(E, p, x):
    """one more round, all its numbers zero"""
    p, S = complete(p), E.rounds
    q = {**p, 'top': np.concatenate([p['top'], p['top'][-1:]])}
    q |= {k: np.concatenate([p[k], np.zeros_like(p[k][:1])]) for k in 'fm'}
    q |= {f'{k}{S}': np.zeros_like(p[f'{k}{S - 1}']) for k in 'uHVWeEBCALJNOxXYhqD'}
    q['mid'] = np.concatenate([p['mid'], p['mid'][-1:]])
    new = Engine(E.instance, q)
    mean = new.means(q, x)[0][S]
    q[f'h{S}'], q[f'q{S}'] = mean[: p['e0'].size], mean[p['e0'].size :]
    if len(q[f'D{S}']):
        q['mid'][S, 0] = new.order(q, x)[0][S]
    return q


def centre(E, p, x):
    """the same function with powers that count from the mean order of the walkers x"""
    p, names = complete(p), 'eEBCAL'
    mean = E.order(p, x)[0]
    out = {**p, 'mid': np.stack([mean, p['mid'][:, 1]], 1)}
    for r in range(E.rounds):
        rows = np.concatenate([np.concatenate([p[f'{k}{r}'].ravel() for k in names])[None], p[f'D{r}']])
        t = (mean[r] - p['mid'][r, 0]) / p['mid'][r, 1]  # y = y' + t
        rows = np.array([sum(comb(j, i) * t ** (j - i) * rows[j] for j in range(i, len(rows))) for i in range(len(rows))])
        cut = np.cumsum([p[f'{k}{r}'].size for k in names])[:-1]
        out |= {f'{k}{r}': v.reshape(p[f'{k}{r}'].shape) for k, v in zip(names, np.split(rows[0], cut))}
        out[f'D{r}'] = rows[1:]
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('out')
    ap.add_argument('--order', type=int, default=0)
    ap.add_argument('--span', type=float, default=0.0)
    ap.add_argument('--first', type=int, default=0, help='the first round (from 0) that gets them')
    ap.add_argument('--scale', type=float, default=0.1, help='unit of the order')
    ap.add_argument('--round', action='store_true')
    ap.add_argument('--centre', action='store_true')
    ap.add_argument('--walkers', type=int, default=512)
    a = ap.parse_args()
    s, inst, p0 = load(a.state)
    x, E0 = np.asarray(s['x'][: a.walkers], float), Engine(inst, p0)
    p, E = p0, E0
    assert not (a.order or a.centre) or 'lattice' in p0, 'only a crystal has an order'
    if a.order:
        p = with_order(E, p, x, a.order, a.span, a.first, a.scale)
        E = Engine(inst, p)
    if a.centre:
        p = centre(E, p, x)
        E = Engine(inst, p)
    if a.round:
        p = with_round(E, p, x)
        E = Engine(inst, p)
    d = [Engine(inst, q, 'double').run(q, x[:64], 0) for q in (p0, p)]
    same = np.abs(d[0][0] - d[1][0]).max(), (d[0][1] == d[1][1]).all()
    assert same[0] < 1e-7 and same[1], f'another function: {same}'
    o = E.run(p, x, 2)[3]
    dead = [k for k, w in E.where.items() if w.stop > w.start and not np.ptp(o[:, w], axis=0).all() and not (k == 't' and not p['wave'][..., -1].any())]
    np.savez(a.out, **{**{k: v for k, v in s.items() if not k.startswith('p_')}, **{'p_' + k: np.asarray(v) for k, v in p.items()}})
    if 'lattice' in p and any(len(p[f'D{r}']) for r in range(E.rounds)):
        m, w = E.order(p, x)
        print('order around the electrons in each round', m.round(3), 'spread', w.round(3), 'counted from', p['mid'][:, 0].round(3), 'in units of', p['mid'][:, 1])
    print('%d numbers, %d before; log|psi| changes by %.1e at most; numbers that change nothing: %s' % (E.size, E0.size, same[0], dead or 'none'))
