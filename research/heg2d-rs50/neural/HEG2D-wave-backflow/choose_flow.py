# SPDX-License-Identifier: Apache-2.0
import numpy as np
from pathlib import Path
folder=Path('flow')
fitseeds=[642817,642818,642819,642820]
idx=np.flatnonzero(np.load('models.npz')['twelve'])
def fit():
    info=[np.load(folder/f'fit{s}.npz') for s in fitseeds]
    f=np.vstack([a['forces'] for a in info])
    g,se=f.mean(0),f.std(0,ddof=1)/np.sqrt(len(f))
    h,c=[np.mean([a[k] for a in info],0) for k in ['h','cov']]
    print('idx,force,stderr,t,curvature,sd')
    print(np.column_stack([idx,g,se,g/se,h.diagonal(),np.sqrt(c.diagonal())]).round(4))
    r=h+.15*np.diag(h.diagonal())+20*c
    print('eigen',np.linalg.eigvalsh(r))
    assert np.linalg.eigvalsh(r).min()>0
    best=-np.linalg.solve(r,g)
    print('solution',best,'bound',abs(best).sum(),'sd',np.sqrt(best@c@best))
    return g,h,c,best

def compile_models():
    g,h,c,best=fit()
    # Three triads differing by the orientation and magnitude of the shorter waves.
    shape=np.isin(idx,[46,106,164]).astype(float)
    r=h+.15*np.diag(h.diagonal())+20*c
    one=-shape*(g@shape)/(shape@r@shape)
    return {'full':best,'shared':one}
if __name__=='__main__':
    frozen=compile_models()
    for tag,p in frozen.items():
        print(tag,p,abs(p).sum())
    if (folder/'frozen.npz').exists():
        for k,v in frozen.items(): np.testing.assert_allclose(v,np.load(folder/'frozen.npz')[k],atol=1e-12)
        print('Frozen models reproduced')
    else: np.savez(folder/'frozen.npz',**frozen)
