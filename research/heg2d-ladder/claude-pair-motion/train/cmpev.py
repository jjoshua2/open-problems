"""cmpev.py CELL FIRST.blocks SECOND.blocks OUT.npz : fixtures for `verify.py compare-evaluators` from our compiled kernel.
8 recorded samples of each full run with the log|psi| and kinetic energy that run used (sign: the same kernel, asked again),
and 4 random configurations with a cluster of 9 electrons squeezed to 0.6 of its size (kernel only)."""
import sys, os, glob, json, numpy as np
H = '/home/claude/pm/'; cell, b1, b2, out = sys.argv[1:5]
sys.path[:0] = [H + 'bx/qmbl-heg2d-pair-motion/train', H + 'bx/qmbl-heg2d-pair-motion'] if cell.startswith('113') else [os.environ['PMCODE'] + '/train', os.environ['PMCODE']]
from model import make_cfg
from engine import Engine
inst = json.load(open(f'{H}inst{cell}.json')); p = {k: np.asarray(v) for k, v in np.load(f'{H}r/{cell}/params.npz').items()}
c = make_cfg(nup=int(inst['params']['N_up']), ndn=int(inst['params']['N_dn']), layers=sum(k.startswith('ws') for k in p), K=p['u'].shape[1], npw=p['pw'].shape[0], H=p['b0'].size, rs=float(inst['params']['rs']))
E = Engine(c, p, 'double'); rng = np.random.default_rng(7); X, L, T = [], [], []
for b in (b1, b2):
    S = sorted(glob.glob(b + '/smp_*.npz')); S = [s for s in S if 'tmp' not in s]; B = sorted(b + '/' + f for f in os.listdir(b) if f[0] == '0' and 'tmp' not in f)
    assert len(S) == 512 and len(B) == 128, (len(S), len(B))
    for k in np.linspace(0, len(S) - 1, 8).astype(int):
        d = np.load(S[k]); ch = int(rng.integers(128)); X.append(d['x'][ch]); L.append(d['la'][ch]); T.append(np.load(B[k // 32 * 8 + ch // 16])['tl'][ch % 16 * 32 + k % 32])
X = np.array(X); s, la = E.run(p, X, 0)[1::-1]; print('recorded log|psi| against the kernel now', np.abs(la - np.array(L)).max())
e, _, _, l, g = E.energy(p, X); print('recorded kinetic energy against the kernel now', np.abs(l + g - np.array(T)).max())
Y = rng.uniform(size=(4, c.n, 2)) * c.L * c.rs
for y in Y:
    o = y[0]; q = (y - o + c.L * c.rs / 2) % (c.L * c.rs) - c.L * c.rs / 2; i = np.argsort((q**2).sum(1))[:9]; y[i] = o + .6 * q[i]
Y = Y.reshape(4, -1); s2, l2 = E.run(p, Y, 0)[1::-1]; _, _, _, a, g2 = E.energy(p, Y)
lp = np.concatenate([L, l2]) + 1j * np.pi * (np.concatenate([s, s2]) < 0)
np.savez(out, x=np.concatenate([X, Y]), logpsi=lp, kinetic=np.concatenate([T, a + g2])); print(len(lp), 'configurations')
