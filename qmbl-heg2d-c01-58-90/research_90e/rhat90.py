"""Split R-hat of per-chain log|psi| for 90e C-01 walks over a block range.
usage: rhat90.py rundir bmin [bmax]   (1-based blocks, inclusive)"""
import numpy as np, sys
d = sys.argv[1]; b0 = int(sys.argv[2]) - 1; b1 = int(sys.argv[3]) if len(sys.argv) > 3 else None
lp = np.load(d + '/samples.npz')['lp_s'][b0:b1]          # (blocks, chains)
def rhat(X):  # X: (draws, chains)
    n, m = X.shape
    h = n // 2
    S = np.concatenate([X[:h], X[h:2 * h]], axis=1); n = h
    cm = S.mean(0); W = S.var(0, ddof=1).mean(); B = n * cm.var(ddof=1)
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))
print(d, 'blocks', b0 + 1, '-', (b1 if b1 else len(lp) + b0), 'split R-hat log|psi| all chains: %.4f' % rhat(lp))
good = np.where(lp[-1] > -10)[0]
print('  excluding chains with last log|psi| <= -10:', len(good), 'chains, R-hat %.4f' % rhat(lp[:, good]), 'excluded', sorted(set(range(lp.shape[1])) - set(good)))
