"""Baseline <S^2> from the swap ratios stored in an rw file (prefix of done configs), with chain errors."""
import sys, numpy as np, rwanal as A
name, path = sys.argv[1], sys.argv[2]
R = A.load(path, name); m = R['m']
s20 = m - R['nsw_all'] / R['rat0'].shape[1] * R['rat0'].sum(1)
e, s = A.chain_stats(s20, R['chains'])
print(name, 'nconf', len(s20), 'chains', len(np.unique(R['chains'])), 'baseline <S^2> %.3f +- %.3f  median %.3f  sd %.3f' % (e, s, np.median(s20), s20.std()))
