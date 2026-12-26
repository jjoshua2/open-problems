import os, sys
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, '/workspace/x_heg2d_dense/src/qmbl-heg2d-pair-motion/train')
import numpy as np
from model import make_cfg
from engine import Engine, SpinZero

tag, nup, rs, seed = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
nsamp = int(sys.argv[5])
p = {k: np.asarray(v, float) for k, v in np.load(f'/workspace/x_heg2d_dense/src/research/dense-2d-gas/pair-motion/params/{tag}.npz').items()}
nl = sum(k.startswith('ws') for k in p)
c = make_cfg(nup=nup, ndn=nup, rs=rs, K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, layers=nl,
             As=p['ws0'].shape[2], Av=p['wv0'].shape[2], At=p['wt0'].shape[2], Mv=p['P0'].shape[0], Mt=p['Pt0'].shape[0], Mx=p['X10'].shape[0])
Ef = Engine(c, p, 'float')
Ed = Engine(c, p, 'double')
L = c.L * c.rs
nw = 256
rng = np.random.default_rng(seed)
x = rng.uniform(size=(nw, 2*c.n)) * L
tau = float(os.environ.get('TAU', '0.002'))
cap2 = 25 * (5 / c.rs) ** 1.55
for t, steps in ((0.05, 40), (0.2, 40), (0.5, 60), (1.0, 200)):
    x, a = Ef.sample(p, x, t*tau, steps, cap2, seed + int(100*t))
x, a = Ef.sample(p, x, tau, 600, cap2, seed+9)
print('thermal acc', a, flush=True)

def spin_q(x):
    # q = S^2 psi / psi = nup - sum_{i up, j down} psi(swap)/psi
    n = len(x)
    l0, s0 = Ed.run(p, x, 0)[:2]
    q = np.full(n, float(nup))
    xr = x.reshape(n, c.n, 2)
    j = np.arange(nup)
    for i in range(nup):
        y = np.repeat(xr[:, None, :, :], nup, 1)
        y[:, j, i] = xr[:, nup:]
        y[:, j, nup + j] = xr[:, None, i]
        l, t = Ed.run(p, y.reshape(-1, 2*c.n), 0)[:2]
        q -= (np.exp(l - np.repeat(l0, nup)) * t * np.repeat(s0, nup)).reshape(n, nup).sum(1)
    return q

qs, es, ep, e0s = [], [], [], []
S = SpinZero(Ed, 1/7, bunch=32, exact=Ed)
nblk = int(np.ceil(nsamp / nw))
for b in range(nblk):
    x, a = Ef.sample(p, x, tau, 10, cap2, seed + 2000 + b)
    q = spin_q(x)
    e = Ed.energy(p, x)[0] / c.n
    e0 = S.energy(p, x)[0] / c.n
    qs.append(q); es.append(e); e0s.append(e0)
    if b % 4 == 0:
        print('block', b, 'acc', a, 'qmean', q.mean(), flush=True)
q = np.concatenate(qs); e = np.concatenate(es); e0 = np.concatenate(e0s)
# clip parent energy tails as direct.py
med = np.median(e); top = 12*np.median(np.abs(e-med))
ec = np.clip(e, med-top, med+top)
print('n', len(q), '<S2>', q.mean(), 'var', q.var(), 'parent', e.mean(), 'spin', e0.mean())
print('cov(q,E) Ha/e', np.cov(q, ec)[0,1])
# slope dE/d<S2> roughly -cov(q,E)/var(q) for removing spin? 
# psi' = (1 - a (S2 - <S2>)) psi. 
print('paired diff uHa', (e0-e).mean()*1e6, 'median', np.median(e0-e)*1e6)
np.savez(f'/workspace/x_heg2d_dense/runs/proj_{tag}_seed{seed}.npz', q=q, e=e, e0=e0)
