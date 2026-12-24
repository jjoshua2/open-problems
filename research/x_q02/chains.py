import numpy as np
from mixlib import load
for tag in ('star','pr52'):
    d = load(tag); e = d['eloc']; lp = d['logpsi']; nb = d['nb']
    h = nb // 2
    print(tag, 'blocks', nb)
    for c in range(16):
        print(c, 'U' if c%2==0 else 'C', 'E %.1f  E1 %.1f E2 %.1f  log %.2f log1 %.2f log2 %.2f' % (e[c].mean(), e[c,:h*4].mean(), e[c,h*4:].mean(), lp[c].mean(), lp[c,:h*4].mean(), lp[c,h*4:].mean()))
    # correlation across chains of mean logpsi and mean E
    print('corr chain mean log vs E', np.corrcoef(lp.mean(1), e.mean(1))[0,1])
