"""What a finished state would gain from numbers that it does not have yet (wider ranges of its own terms).

usage: wider.py dump state N
  dump: overlaps, curvatures and forces of all numbers from engine/matrices, run with wider ranges than the state uses, for example
        ../engine/matrices sc 7 7 10 24 24 12 12 9 8,8 state.txt dump 16000 U,Y,S,T,L,M,3v,3a,3r,3d,3z 95 4
The gain is read off twice: from all samples, and from products of different blocks of walkers only, which is free of the noise bias."""
import sys

import numpy as np

from motion import Dump

RIDGE = 3e-3
dump, state, N = Dump(sys.argv[1]), sys.argv[2], int(sys.argv[3])
kind = np.array([name.split()[0] for name in dump.names])
value = np.array([float(name.split()[3]) for name in dump.names])  # value of each number in the state
S, K = dump.S, dump.K
usable = (np.diag(S) > 1e-14) & (np.diag(K) > 0)
root = np.sqrt(np.where(usable, np.diag(K) / np.maximum(np.diag(S), 1e-300), 1))
own = (value != 0) & usable


def gain(mask):
    """energy per electron that one step in these numbers gives, model curvature sqrt(e_i e_j) S_ij, in uHa"""
    i = np.nonzero(mask)[0]
    M = S[np.ix_(i, i)] * np.outer(root[i], root[i])
    d = np.sqrt(np.diag(M))
    inverse = np.linalg.inv(M / np.outer(d, d) + RIDGE * np.eye(len(i)))
    blocks = dump.cov[:, i] / d
    n, total = len(blocks), blocks.sum(0)
    same = -(total / n) @ inverse @ (total / n)
    free = -np.sum((blocks @ inverse) * (total - blocks)) / (n * (n - 1))
    return np.array([same, free]) / N * 1e6


base = gain(own)
print('own numbers      %4d: %6.1f from all samples, %6.1f free of the bias' % (own.sum(), *base))
groups = [('wider ' + k, kind == k) for k in dict.fromkeys(kind)]
groups += [('three electrons', np.char.startswith(kind.astype(str), '3')), ('all of them', kind != '')]
for name, mask in groups:
    new = mask & ~own & usable
    if new.any():
        print('%-16s %4d: %6.1f from all samples, %6.1f free of the bias, beyond the own numbers' % (name, new.sum(), *(gain(own | new) - base)))
