"""python finer.py STATE.npz OUT.npz: the sums over neighbours get the radial functions closer than `first` too (first -> 0), with numbers zero; the state stays the same.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys

from train import *

s, inst, p = load(sys.argv[1])
p = complete(p)
new, ch = int(p['first']), len(p['u0'])
g, l = p['e0'].size // ch, p['B0'].shape[0] // ch
at = lambda size: np.concatenate([np.arange(size) + new + k * (size + new) for k in range(ch)])  # places of the old functions among the new ones
G, L = at(g), at(l)


def put(a, *axes):
    out = np.zeros([n for _, n in axes])
    out[np.ix_(*[i for i, _ in axes])] = a
    return out


for r in range(len(p['top'])):
    many, few = (G, ch * (g + new)), (L, ch * (l + new))
    for k in 'ECAL':
        p[f'{k}{r}'] = put(p[f'{k}{r}'], many, many)
    p[f'B{r}'], p[f'e{r}'], p[f'h{r}'] = put(p[f'B{r}'], few, many), put(p[f'e{r}'], many), put(np.ravel(p[f'h{r}']), many)
    for k, (i, size) in (('H', many), ('V', many), ('W', few)):  # sums over l <= m
        a = np.zeros((size, size))
        u, v = np.triu_indices(len(i))
        a[i[u], i[v]] = p[f'{k}{r}']
        p[f'{k}{r}'] = a[np.triu_indices(size)]
    assert not any(p[f'{k}{r}'].size for k in 'OXY'), 'not written for the sums over the lattice'
p = {**p, 'first': np.array(0), **switched({**p, 'first': 0}, 0)}
for r in range(len(p['top'])):
    p[f'O{r}'], p[f'X{r}'], p[f'Y{r}'] = np.zeros((0, ch * (g + new))), np.zeros((0, ch * (g + new))), np.zeros((ch * (g + new), 0))
E = Engine(inst, p)
mean = E.means(p, s['x'][:512])[0]
for r in range(len(p['top'])):
    keep = np.isin(np.arange(ch * (g + new)), G)
    p[f'h{r}'] = np.where(keep, p[f'h{r}'], mean[r, : ch * (g + new)])
E, old = Engine(inst, p), Engine(inst, load(sys.argv[1])[2])
a, b = E.run(p, s['x'][:512], 0), old.run(load(sys.argv[1])[2], s['x'][:512], 0)
print('%d -> %d numbers; largest change of log|psi| %.1e' % (old.size, E.size, abs(a[0] - b[0]).max()))
s = {k: v for k, v in s.items() if not k.startswith('p_')}
np.savez(sys.argv[2], **s, **{'p_' + k: np.asarray(v) for k, v in p.items()})
