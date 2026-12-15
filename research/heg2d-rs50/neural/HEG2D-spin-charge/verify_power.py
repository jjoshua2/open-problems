# SPDX-License-Identifier: Apache-2.0
"""Check compressed model fits and exports against the stored training moments."""
from pathlib import Path
import numpy as np
import choose_power,choose_signed
out=Path('signed')
ids=list(range(642817,642821))
def verify():
    models,f,h,c=choose_power.fit(ids)
    for name,params in choose_signed.fit(ids)[0].items():
        np.testing.assert_allclose(params,np.load(out/'models.npz')[name],atol=1e-9,rtol=0)
    for name,params in models.items():
        np.testing.assert_allclose(params,np.load(out/'power.npz')[name],atol=1e-9,rtol=0)
    rule=dict(np.load(out/'structure.npz'))
    S=rule.pop('S')
    assert np.all(S>0)
    R=h+.15*np.diag(h.diagonal())+20*c
    for name,v in rule.items():
        a,p=np.split(v,2)
        q=dict(gauss=1/S,replace=1/S,div=np.ones_like(S),corrected=1/S-1,excess=1/S-1)[name]
        np.testing.assert_allclose(a,-q*p,atol=1e-10,rtol=0)
        if name in ('corrected','replace'):
            np.testing.assert_allclose(p,models['both'][17:],atol=1e-10,rtol=0)
        else:
            grad=f+R@v
            np.testing.assert_allclose(grad[17:]-q*grad[:17],0.,atol=1e-9,rtol=0)
    prior=Path('../HEG2D-geometry/geometry/steps18')
    if not prior.exists():prior=Path('geometry/steps18')
    for b in [310052,685120]:
        ref=dict(np.load(prior/f'scaled_{b}.npz'))
        for name in ['both','k3','power','excess','gauss','corrected','replace']:
            w=dict(np.load(out/f'states/{name}_{b}.npz'))
            v=np.r_[w.pop('power_delta'),w.pop('power_flow')]
            assert abs(v[17:]).sum()<.48
            np.testing.assert_allclose(v,(models|rule)[name],atol=1e-10,rtol=0)
            assert w.keys()==ref.keys()
            for k in w:np.testing.assert_array_equal(w[k],ref[k])
    print('Training fits, amplitude constraints and all fourteen checkpoints verified.')
if __name__=='__main__':verify()
