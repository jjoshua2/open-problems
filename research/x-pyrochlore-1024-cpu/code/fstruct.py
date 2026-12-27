import numpy as np, itertools
from growlib import GEOM
def cells(ext): return list(itertools.product(*map(range, ext)))
for fn, ext, nb in (('../prior/pyrochlore_cubic3_n432_12.npz',(3,3,3),16), ('../prior/research_lattice-energy-factor_second_entry_pyrochlore-3x3x3_432_state.npz',(3,3,3),16), ('../prior/sum128.npz',(2,2,2),16), ('../prior/research_lattice-energy-factor_entry_pyrochlore-4x4x4_256_state.npz',(4,4,4),4)):
    f = np.load(fn)['f'].astype(float)
    cs = cells(ext); ix = {c:k for k,c in enumerate(cs)}
    # translation invariance under shifts of cell coordinates
    worst = {}
    for sh in [(1,0,0),(0,1,0),(0,0,1)]:
        d = 0
        for a, ca in enumerate(cs):
            for b, cb in enumerate(cs):
                ca2 = tuple((ca[k]+sh[k]) % ext[k] for k in range(3)); cb2 = tuple((cb[k]+sh[k]) % ext[k] for k in range(3))
                d = max(d, np.abs(f[a*nb:(a+1)*nb, b*nb:(b+1)*nb] - f[ix[ca2]*nb:(ix[ca2]+1)*nb, ix[cb2]*nb:(ix[cb2]+1)*nb]).max())
        worst[sh] = d
    print(fn.split('/')[-1], 'translation diffs', {k: round(v,6) for k,v in worst.items()}, 'sym', np.abs(f-f.T).max(), 'scale', np.abs(f).max())
