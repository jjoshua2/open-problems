"""What the GPU code needs besides state.py: tables of the Ewald sum, zeros for terms an older state lacks, reading and writing of state files. No compiler needed.
The same functions as in train/engine.py and train/train.py of qmbl-gas-rounds. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import json
import os
import time

import numpy as np
from scipy.special import erfc

from state import LIFT_S, WINDOWS

LATER = 75  # what a program returns that stopped because the time in STOP_AT (seconds since 1970) was over: the same command goes on where it was


def over(spare=0.0):
    """is the time over, or will it be in `spare` seconds?"""
    return time.time() + spare > float(os.environ.get('STOP_AT', 'inf'))


def write(name, **arrays):
    """a file of arrays that is never half written"""
    np.savez(name + '.tmp.npz', **arrays)
    os.replace(name + '.tmp.npz', name)


def ewald(c, digits=5.1):
    """Coulomb energy of n electrons in their background with the nearest copies only: what is left out is about erfc(digits), 5e-13 for 5.1 and 1e-9 for 4.3.
    Splitting parameter, constant, weights and integer vectors of the waves"""
    vol, kap = c.box.prod() / len(c.points), digits / c.rc
    top = 2 * kap * digits
    m = np.ceil(top * c.box / (2 * np.pi)).astype(int)
    g = np.stack(np.meshgrid(*[np.arange(-a, a + 1) for a in m], indexing='ij'), -1).reshape(-1, c.dim)
    g = g[np.abs(np.exp(2j * np.pi * g @ (c.points / c.box).T).sum(1)) > 1e-6]
    g = g[[tuple(v) > (0,) * c.dim for v in g.tolist()]]
    k = np.linalg.norm(2 * np.pi * g / c.box, axis=1)
    g, k = g[k < top], k[k < top]
    if c.dim == 3:
        w, back = 4 * np.pi / vol * np.exp(-((k / (2 * kap)) ** 2)) / k**2, np.pi / (2 * vol * kap**2)
    else:
        w, back = 2 * np.pi / vol * erfc(k / (2 * kap)) / k, np.sqrt(np.pi) / (vol * kap)
    return kap, -c.n * kap / np.sqrt(np.pi) - back * c.n**2, w, g


def waves_of(p):
    """the shortest waves of the lattice, each with its sign for the down spins, and their stars: with both spins first those of the spins, then those of the charge"""
    G = 2 * np.pi * np.linalg.inv(p['lattice']).T
    dim = len(G)
    m = np.stack(np.meshgrid(*[np.arange(-3, 4)] * dim, indexing='ij'), -1).reshape(-1, dim)
    m = m[[tuple(v) > (0,) * dim for v in m.tolist()]]
    g, sign, out, star = m @ G, np.prod(np.where(m % 2 == 0, 1.0, p['down']), 1), [], []
    k2 = (g**2).sum(1)
    for s in (-1, 1):
        if (sign == s).any():
            use = (sign == s) & (k2 < 1.35 * k2[sign == s].min())
            out.append(np.concatenate([g, sign[:, None]], 1)[use])
            star += [len(out) - 1] * use.sum()
    return np.concatenate(out), np.array(star)


def seen(p, stars, wide=1.0):
    """zeros for the terms with the lattice as each electron sees it around itself"""
    G, M = p['e0'].size, stars * WINDOWS
    size = dict(q=M, J=M, N=M * (M + 1) // 2, O=(M, G), x=M, X=(M, G + M), Y=(G, M))
    return {'wide': np.array(float(wide)), **{f'{k}{r}': np.zeros(v) for r in range(len(p['top'])) for k, v in size.items()}}


def switched(p, powers=2, span=0.0, first=0):
    """zeros for what the numbers of the moves gain with the order around each electron (within `span`; 0: of the whole cell) and with its square, from round `first` on"""
    size = sum(p[f'{k}0'].size for k in 'eEBCAL')
    return {'span': np.array(float(span)), 'mid': np.tile([0.5, 0.1], (len(p['top']), 1)), **{f'D{r}': np.zeros((powers * (r >= first), size)) for r in range(len(p['top']))}}


def complete(p):
    """zeros for the terms that an older state doesn't have"""
    S, G = len(p['top']), p['e0'].size
    if 'C0' not in p:
        p = {**p, **{f'{k}{r}': np.zeros((G, G)) for r in range(S) for k in 'CAL'}}
    if 'lattice' in p and 'order' not in p:
        p = {**p, **dict(zip(('order', 'star'), waves_of(p)))}
    if 'f' not in p:
        p = {'star': np.zeros(len(p.get('order', [])), int), **p}
        stars = int(p['star'].max()) + 1 if len(p['star']) else 0
        p = {**p, 'f': np.zeros((S + 1, stars, 3)), 'm': np.zeros((S, stars, 3))}
    if 'q0' not in p:
        p = {**p, **seen(p, 0)}
    if 'cs' not in p:
        p = {**p, 'cs': np.zeros((2, 0)), 'bs': np.zeros((2, 0))}
    if 'cq' not in p:
        p = {**p, 'cq': np.zeros((0, len(LIFT_S)))}
    if 'D0' not in p:
        p = {**p, **switched(p, 0)}
    if 'P2' not in p:
        p = {**p, 'P2': np.zeros((0, 4, 3))}
    return p


def load(name):
    """a state file of the training: everything in it, the instance, the numbers of the state"""
    s = dict(np.load(name, allow_pickle=True))
    return s, json.loads(str(s['instance'])), {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}


def save(name, s, p, x, tau, log=()):
    """the same file again with new numbers p, positions x (walkers, n * dim) in bohr and time step tau in bohr^2: programs of qmbl-gas-rounds read it"""
    write(name, instance=s['instance'], **({'site': s['site']} if 'site' in s else {}), x=x, tau=tau, log=np.array(log), **{'p_' + k: np.asarray(v) for k, v in p.items()})
