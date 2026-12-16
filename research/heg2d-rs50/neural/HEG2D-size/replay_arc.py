# SPDX-License-Identifier: Apache-2.0
"""Quick replay from the immutable draws, paired energy arrays and density tangents."""
from replay_modes import same
from arc_results import read,study,root,locked
import arc_lock,arc_affine,arc_density,arc_score,arc_components,arc_tangent,arc_bridge,arc_balance
import numpy as np
import arc_metric,arc_prices
import arc_residual

def replay():
    plan=locked('fresh')
    same(arc_lock.versions(26,50,arc_lock.long)['center']*2.5,plan['proposal'])
    for key,arms in plan['pred'].items():
        for tag,d in arms.items():same(arc_lock.model(int(key),tag),d['b'])
    same(arc_affine.extended(),locked('far'))
    same(arc_density.plan36(),locked('dense'))
    same(arc_density.native(),dict(np.load(root/'dense_model.npz')))
    same(arc_bridge.setup(),locked('bridge'))
    same(arc_balance.equilibrium(),locked('balance'))
    for i,name in enumerate(('fresh','far','dense','bridge','balance','metric')):
        assert int(np.load(root/(name+'.npz'))['seed'])==1781500+100*i
        z=dict(np.load(root/(name+'_arms.npz')))
        same(arc_score.report(name,z),read(name+'_results'))
        check=read(name+'_checks')
        assert max(check['errors'])<1e-6 and max(check['stress'].values())<0
    assert all(max(t.values())<0 for t in read('pressure').values())
    same(arc_components.dense_score(dict(np.load(root/'components.npz'))),read('components'))
    for name in ('dense','train','cap'):
        q=np.load(root/(name+'_slope.npz'))
        assert float(q['error'])<3e-4
        same(arc_tangent.analyze(name,q['z'],float(q['error'])),read(name+'_slope'))
    same(arc_metric.plan(),locked('metric'))
    same(arc_metric.density.native(.84),dict(np.load(root/'metric_model.npz')))
    same(arc_prices.collect(),read('prices'))
    same(arc_residual.probe(),read('residual'))
    same(study(),read('decisions'))
    print('ARC replay passed including missed and rejected tests.')
if __name__=='__main__':replay()
