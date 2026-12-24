import numpy as np, sys
from mixlib import load, chain_stats
W = int(sys.argv[1]) if len(sys.argv) > 1 else 20
for tag in ('star', 'pr52'):
    d = load(tag); e = d['eloc']; lp = d['logpsi']; kg = e - d['kgrad']; nb = d['nb']
    print(tag, nb)
    for a in range(0, nb, W):
        s = slice(a*4, min(a+W, nb)*4)
        u = chain_stats(e[0::2, s]); c = chain_stats(e[1::2, s]); k = chain_stats(kg[:, s])
        print('  %4d-%4d U %9.1f+-%.1f C %9.1f+-%.1f gap %7.1f+-%.1f kgap %7.1f+-%.1f logU-C %.2f' % (a, min(a+W, nb), u[0], u[1], c[0], c[1], u[0]-c[0], np.hypot(u[1], c[1]), k[0], k[1], lp[0::2, s].mean()-lp[1::2, s].mean()))
