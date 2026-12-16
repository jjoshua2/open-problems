# SPDX-License-Identifier: Apache-2.0
"""A single separate capped step after the ten-term mapped correction."""
from length_force import *
from first_score import source
from adjust_draw import params,cell26
from first_bridge import at,logs
from first_combo import guide
tests=dict(t1=(50,2600100),t2=(50,2600200),t3=(42,2600300),t4=(42,2600400))
def plan():
    a=ap.read('plan')['arms']['shape']
    t=np.load('adjust/source.npz')
    v=np.mean([np.load(folder/(n+'_force.npz'))['d'][1] for n in runs],0)
    H=basis()['hidden']
    d=-.25*H@(H.T@v)
    b=np.pad(d,(0,ap.n-ap.width))
    return dict(shape=a,step=dict(b=b,offset=b@t['mu']),tests=tests,
                cost=b@t['K']@b,source_forecast=-v@d-b@t['K']@b)
def trial(r):
    a=ap.json.loads((folder/'trial.json').read_text())
    b,c=zip(*[(ap.adapt(a[k]['b'],False,r),a[k]['offset']*np.sqrt(r/50)) for k in ('shape','step')])
    return np.stack(b,1),np.array(c)
def draw(k):
    r,seed=tests[k]
    a,rates=cell26.draw(params(False,r,True),seed,14400)
    assert np.isfinite(a).all() and rates[:,0].min()>0
    x=a[:,:,:52].reshape(-1,26,2).copy()
    np.testing.assert_allclose(logs(x,guide('ref',r)),a[:,:,53].ravel(),atol=1e-7,rtol=0)
    np.savez_compressed(folder/(k+'.npz'),x=x,q=a[:,:,53],rates=rates,r=r,seed=seed)
    print(k,'drawn',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:save(folder/'trial.json',plan())
    else:
        for k in sys.argv[1:]:draw(k)
