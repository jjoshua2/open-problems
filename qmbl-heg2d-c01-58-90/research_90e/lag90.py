"""Per-chain lag diagnostics for 90e C-01 walks: per-block chain mean/median/lag counts and lagging-chain indices."""
import numpy as np, sys
for d in sys.argv[1:]:
    S = np.load(d + '/samples.npz'); lp = S['lp_s']
    print('==', d, 'blocks', len(lp), 'chains', lp.shape[1])
    for b in range(len(lp)):
        l = lp[b]; lag = np.where(l < -10)[0]
        print('block %2d mean %8.2f median %7.2f min %8.1f n<-10 %2d n<-50 %2d lag_idx %s' % (b + 1, l.mean(), np.median(l), l.min(), len(lag), (l < -50).sum(), lag.tolist()))
    good = lp[-1] > -10
    print('last block: equilibrated chains (log|psi|>-10):', int(good.sum()), 'mean over them %.2f' % lp[-1][good].mean())
