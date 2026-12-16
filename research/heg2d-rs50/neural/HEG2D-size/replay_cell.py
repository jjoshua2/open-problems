# SPDX-License-Identifier: Apache-2.0
"""Fast replay from stored two-column arms. No environment-specific cache is needed."""
import cell_score,cell_cross,cell_scale,cell_hold_score,cell_center
from cell_score import root,np,json,save
from replay_modes import same
def read(k):return json.loads((root/(k+'.json')).read_text())
def conclusions():
    q=read('trishort42_results')['gains']['interaction']
    p=read('trishort30_results')['gains']['interaction']
    assert p['admit'] and q['admit']
    a,b=p['value'],q['value']
    alpha=np.log(a[0]/b[0])/np.log(42/30)
    se=np.hypot(a[1]/a[0],b[1]/b[0])/np.log(42/30)
    def sign(key,comparison):
        d=[read(n+'_cross')[key][comparison] for n in cell_cross.testsets]
        return dict(positive=sum(i['value'][0]>0 and i['admit'] for i in d),admitted=sum(i['admit'] for i in d))
    return dict(triangular_exponent=[alpha,se],vs_square16=sign('16_joint_all','vssquare'),
                vs_square24=sign('24_joint_all','vssquare'),vs_base16=sign('16_joint_all','vsbase'),
                iso24=sign('24_iso','vsbase'))
def replay():
    same(cell_center.constants(),read("uniform"))
    for k,seed in [('tri42',1790100),('trishort42',1790200),('trishort30',1790300),('hold',1790400)]:
        data=np.load(root/(k+'.npz'))
        assert int(data['seed'])==seed
        if k!='hold':
            state=np.load(root/(k+'_eval.npz'))
            np.testing.assert_allclose(data['data'][:,:,:52],state['rows'][:,:,2:54],atol=0,rtol=0)
            np.testing.assert_allclose(state['log'].reshape(24,80)+state['shift'],data['data'][:,:,53],atol=1e-7,rtol=0)
    for k in ['tri42','trishort42','trishort30','metric','hold',*cell_cross.testsets]:
        check=read(k+'_checks')
        assert max(check['pressure'].values())<0 and max(check['errors'].values())<1e-6
        if k in ['tri42','metric']:
            assert max(read(k+'_dev').values())<0
            assert max(read('inverse')[k])<1e-7
        if k in ['tri42','metric','trishort42','trishort30']:
            same(cell_score.report(k),read(k+'_results'))
        if k in cell_cross.testsets:
            same(cell_cross.score(k),read(k+'_cross'))
        if k in ['metric',*cell_cross.testsets]:
            same(cell_scale.score_scale(k),read(k+'_scale'))
            same(cell_center.center_score(k),read(k+'_center'))
            z=np.load(root/(k+'_center.npz'))
            copies=np.load(root/(k+'_scale.npz'))
            for key in ('16old','24fit'):
                np.testing.assert_allclose(z[key[:2]+'_raw'],copies[key+'_four_copy'],atol=1.e-7,rtol=0)
            old=np.load('arc/'+k+'_arms.npz')
            new=np.load(root/(k+'_arms.npz'))
            for t in new:
                if t in old and (k!='fresh' or t.endswith('_old')):
                    np.testing.assert_allclose(old[t],new[t],atol=1e-6,rtol=0)
    same(cell_hold_score.hold(),read('hold_results'))
    same(conclusions(),read('summary'))
    print('Cell replay passed, including rejected comparisons.')
if __name__=='__main__':replay()
