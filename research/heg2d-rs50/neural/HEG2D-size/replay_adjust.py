# SPDX-License-Identifier: Apache-2.0
"""Check the source fit, frozen amplitudes, all safety decisions and controls."""
from adjust_score import *
import adjust_force as af, adjust_ablate as aa, adjust_stress as stress
import adjust_audit
from replay_residual import same
def unit():
    # Duplicate, change-of-representation and exact block solve on a synthetic model.
    rng=np.random.default_rng(1316)
    A=rng.normal(size=(35,7))
    A[:,6]=A[:,0]-2*A[:,3]
    K=A.T@A
    d=rng.normal(size=6)
    R,H=residual(K,list(range(4)),[4,5,6])
    assert np.linalg.norm(A@R[:,-1])<1.e-10
    R=R[:,:2]
    assert abs((K@R)[:4]).max()<1.e-10
    B=A.copy()
    B[:,4:6]+=A[:,:4]@rng.normal(size=(4,2))
    S,_=residual(B.T@B,list(range(4)),[4,5])
    np.testing.assert_allclose(A@R,B@S,atol=1.e-11)
    v=np.pad(np.linalg.solve(K[:4,:4],d[:4]),(0,2))
    v+=R[:6]@np.linalg.solve(R.T@K@R,R[:6].T@d)
    np.testing.assert_allclose(K[:6,:6]@v,d,atol=1.e-11)
    x=np.linspace(-4,4,61)
    np.testing.assert_allclose((cap(x+1.e-6)[0]-cap(x-1.e-6)[0])/2.e-6,cap(x)[1],atol=1.e-9)
def replay(names):
    unit()
    same(train(),read('plan'))
    for k,v in read('inverse').items():assert max(v)<1.e-7
    # Verify the source archive against the independently archived test components.
    t=dict(np.load(root/'source.npz'))
    x,y=[np.load(root/(k+'_pack.npz')) for k in training]
    for j in ('mu','d','K'):same(t[j],(x[j]+y[j])/2)
    same(t['djk'],np.vstack([t['d']+(a['djk']-a['d'])/2 for a in [x,y]]))
    reports={}
    for k in names:
        if k in draws or k==stress.name:
            a=np.load(root/(k+'.npz'))
            e=np.load(root/(k+'_eval.npz'))
            assert (bool(a['tri']),int(a['r']),int(a['seed']))==draws.get(k,(False,50,stress.seed))
            if k==stress.name:assert int(a['warmup'])==stress.warmup
            np.testing.assert_array_equal(e['rows'][:,:,2:54],a['data'][:,:,:52])
            np.testing.assert_allclose(e['log'].reshape(24,80)+e['shift'],a['data'][:,:,53],atol=1.e-7,rtol=0)
        assert max(read(k+'_check').values())<3.e-5
        reports[k]=report(k)
        same(reports[k],read(k+'_report'))
        if k==stress.name:same(stress.stress(),read('stress'))
        else:same(af.force(k),read(k+'_force'))
        if k in draws or k==stress.name:same(aa.result(k),read(k+'_ablate'))
        print(k,'verified',flush=True)
    if set(names)>=set(cases):
        same(summary(reports),read('summary'))
        same(adjust_audit.audit(),read("audit"))
        same(dict(groups=aa.study(),pooled=aa.pair(read('new50_ablate'),read('new50b_ablate'))),read('controls'))
if __name__=='__main__':replay(sys.argv[1:] or cases+[stress.name])
