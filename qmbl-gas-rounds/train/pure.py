"""python pure.py STATE.npz OUT.npz: a liquid with both spins (closed shells, N_up = N_dn) becomes a start of total spin 0 (`pure` of state.py): one kind of partners, no waves of the spin density, the
functions of opposite spins for all pairs, the moves the mean of the two kinds. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""
import sys

from train import *

s, inst, p = load(sys.argv[1])
p = complete(p)
if len(p['u0']) == 2:
    G, L = p['e0'].size // 2, p['B0'].shape[0] // 2
    q = {k: v for k, v in p.items() if k[:-1] not in ('u', 'h', 'H', 'V', 'W', 'e', 'E', 'B', 'C', 'A', 'L') or not k[-1].isdigit()}
    for r in range(len(p['top'])):
        q[f'u{r}'] = p[f'u{r}'][1:]
        q[f'h{r}'] = p[f'h{r}'].reshape(2, G).sum(0)
        q[f'e{r}'] = p[f'e{r}'].reshape(2, G).mean(0)
        for k in 'ECA':
            q[k + str(r)] = p[k + str(r)].reshape(2, G, 2, G).mean((0, 2))
        q[f'L{r}'] = p[f'L{r}'].reshape(2, G, 2, G).mean((0, 2))
        q[f'B{r}'] = p[f'B{r}'].reshape(2, L, 2, G).mean((0, 2))
        for k, m in (('H', G), ('V', G), ('W', L)):  # sum over l <= m of v_lm s_l s_m
            i, j = np.triu_indices(2 * m)
            M = np.zeros((m, m))
            np.add.at(M, (np.minimum(i % m, j % m), np.maximum(i % m, j % m)), p[k + str(r)] / 4)
            q[k + str(r)] = M[np.triu_indices(m)]
    p = q
p |= {'pure': np.array(1), 'cs': np.zeros((2, 0)), 'bs': np.zeros((2, 0))}
if p['P2'].size:
    p['P2'] = np.stack([p['P2'][1 if p['P2'][1].any() else 0]] * 2)
eng = Engine(inst, p)
x, tau = s['x'], float(s['tau'])
for i in range(12):
    x, _, ac = eng.sample(p, x, tau, 10, i)
    tau *= np.exp(1.5 * (ac - 0.6))
e = eng.energy(p, x)[0] / eng.n * 1e6
np.savez(sys.argv[2], instance=json.dumps(inst), x=x, tau=tau, **{'p_' + k: np.asarray(b) for k, b in p.items()})
print('%d numbers; sampled %.1f +- %.1f, median %.1f, spread %.1f, acceptance %.2f' % (eng.size, e.mean(), e.std() / len(e) ** 0.5, np.median(e), e.std(), ac))
