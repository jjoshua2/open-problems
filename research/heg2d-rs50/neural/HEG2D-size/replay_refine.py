# SPDX-License-Identifier: Apache-2.0
"""Paired estimates and diagnostics, including negative results."""
from refine_pack import *
import refine_tilt as tilt
from replay_modes import same
def ref(k):return json.loads((root/(k+'.json')).read_text())
def replay():
    for r0 in [30,50]:
        name=str(r0)
        instance,p=trial(r0)
        same(p,dict(np.load(state(r0))))
        same(instance,json.loads(Path('instances',cell(r0)+'.json').read_text()))
        same(models(r0),ref('directions')[name])
        d=rt.check(name,r0,unpack(name))
        same(d,ref('score'+name))
        assert d['gains']['angular']['ok_sampling']
    import refine_pair
    same(refine_pair.candidates(),ref("pairs"))
    same(candidates(),ref('pairs'))
    d=ref('neural_search')
    same(step(np.array(d['d']),np.array(d['h']),slice(6),.001),candidates()['pair'])
    for name,t in [('neural',load()),('second',second())]:
        d=assess(unpack(name),t)
        same(d,ref(name+'_paired'))
        assert d['gains']['pair']['ok_sampling']
    same(tilt.report(tilt.data(),np.load(root/'tilt_arms.npz')['z']),ref('tilt'))
    for f in sorted(root.glob('check_*.json')):
        a=json.loads(f.read_text())
        assert max(a['stress'].values())<0
        for key in ['errors','full_errors']:
            if key in a:assert max(a[key])<1e-6
        if 'base' in a:
            assert max(a['base']['stress'].values())<0
            assert max(v for j,v in a['base'].items() if j!='stress')<1e-5
    if '--full' in sys.argv:
        same(tilt.plan(),ref('proposal'))
        same(rn.measure(),ref('neural'))
        same(tilt.compute(tilt.data()),np.load(root/'tilt_arms.npz')['z'])
        for name,t in [('neural',load()),('second',second())]:
            same(tilt.old16.measure(t),ref('long_'+name))
        for r0 in [30,50]:
            same(rt.check(str(r0),r0,rt.fresh(r0)),ref('score'+str(r0)))
    print('Verified both fresh angular tests, neural paired estimates, proposal comparisons and validation records.')
if __name__=='__main__':replay()
