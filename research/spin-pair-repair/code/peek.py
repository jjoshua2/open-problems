import sys, numpy as np, rwanal as A
for s in sys.argv[1:]:
    R = A.load(f'../out/rw_square_58_P_29_29_{s}.npz', f'square_58_P_29_29_{s}')
    o = A.evaluate(R, np.zeros(12))
    print(s, 'nconf', o['nconf'], 'chains', len(np.unique(R['chains'])), 'E0 %.1f +- %.1f uHa/e'%(o['E0_uhae'], o['E0_err']), 'S2 %+.3f +- %.3f'%(o['S20'], o['S20_err']))
