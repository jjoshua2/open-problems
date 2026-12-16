# SPDX-License-Identifier: Apache-2.0
"""Replay archived claims including held-out, unscored and rejected comparisons."""
import star_return as ret
from star_charge import score_charge
from star_summary import *
from replay_modes import same
def replay():
    for v in read('validation').values():
        assert max(v['error'])<1.e-6 and max(v['pressure'].values())<0
    same(second(),read('second'))
    same(forecast_new(),read('third'))
    for group in ['first','second','third']:
        for name,d in read(group).items():
            n,tri,r,z=fetch(name)
            assert int(z['seed'])==d['seed'] and [n,tri,r]==[d[k] for k in ('n','tri','r')]
            assert z['data'].shape==(24,80,2*n+2)
            same(theory(n,tri,r),d['forecast'])
            v=read(name+'_checks')
            assert max(v['errors'].values())<1e-6 and v['rotation_sign']==(-1)**((n-1)//(6 if tri else 4))
            assert np.load(root/(name+'_energy.npz'))['error']<1.e-7
            same(report(name),read(name+'_results'))
            if group!='third':same(score_charge(name),read(name+'_charge'))
            if group=='first':same(score_stein(name),read(name+'_stein'))
            same(score_gauss(name),read(name+'_gauss'))
    for name in ret.cases:
        assert read(name+'_return_guard')['grad']<1.e-6
        same(ret.return_score(name),read(name+'_return'))
    same(summary(),read('summary'))
    assert not safety('t7')['ok']
    print('Polarized cell transfer, density predictions and 26-electron comparisons verified.')
if __name__=='__main__':replay()
