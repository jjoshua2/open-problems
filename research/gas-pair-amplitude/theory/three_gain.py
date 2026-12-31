"""What three-electron terms gain in a measured state when other terms can adjust, in the quadratic model of the energy.
First: engine/matrices sc 7 7 1 24 24 6 6 3 4 state.txt base 24000 U,3v,3a      state: any state of the cell without three-electron terms
usage: three_gain.py base N adjusted_groups file1 file2 ...      adjusted_groups: U, or U,Y,S,T,L if matrices measured them; files: parameter files whose 3v and 3a numbers are compared"""
import sys
import numpy as np


def numbers(file):
    rows = [l.split() for l in open(file) if l[:2] in ('3v', '3a')]; return {(w[0], int(w[1]), int(w[2])): float(w[3]) for w in rows}


def solve(A, B):
    d = np.sqrt(np.maximum(np.diag(A), 1e-14)); return (np.linalg.solve(A / d / d[:, None] + 1e-4 * np.eye(len(A)), (B.T / d).T).T / d).T


base, N, groups, files = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','), sys.argv[4:]; names = [l.split() for l in open(base + '.txt')]; names = [(w[0], int(w[1]), int(w[2])) for w in names]; m = len(names)
raw = np.fromfile(base + '.bin'); K = raw[2 * m * m:4 * m * m].reshape(2, m, m).mean(0); K = (K + K.T) / 2; force = raw[4 * m * m:].reshape(-1, m); U = [i for i, n in enumerate(names) if n[0] in groups]; T = [i for i, n in enumerate(names) if n[0][0] == '3']
KT, KU, KUU = K[np.ix_(T, T)], K[np.ix_(U, T)], K[np.ix_(U, U)]; eff = KT - KU.T @ solve(KUU, KU); F = np.array([f[T] - KU.T @ solve(KUU, f[U]) for f in force]); unit = 1e6 / N; x = []
for file in files:
    n = numbers(file); v = np.array([n.get(names[i], 0.) for i in T]); x.append(v); b = 2 * F @ v; q = v @ eff @ v; a = b.mean()
    print('%s: %.1f(%.1f) µHa per electron at full strength, best at %.2f times the strength with %.1f' % (file, (a + q) * unit, b.std(ddof=1) / len(b) ** .5 * unit, -a / 2 / q, -a * a / 4 / q * unit))
for i in range(len(x)):
    for j in range(i): print('overlap of %s and %s: %.3f' % (files[i], files[j], x[i] @ eff @ x[j] / np.sqrt((x[i] @ eff @ x[i]) * (x[j] @ eff @ x[j]))))
