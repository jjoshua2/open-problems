# SPDX-License-Identifier: Apache-2.0
"""Reconstruct training solutions and check all exported parameters without JAX."""
from design_multi import *
from radial_multi import radial
from shape_multi import shape,basis
from export_multi import tags
def verify():
    z=moments()
    prior=Path('../HEG2D-spin-charge/signed')
    states=Path('../HEG2D-geometry/geometry/steps18')
    if not prior.is_dir():prior=Path('signed');states=Path('geometry/steps18')
    m=dict(np.load(root/'experiment.npz'))|dict(np.load(root/'radial.npz'))
    assert len(z[3])==76
    k=np.r_[0:17,76:93]
    for s in trainids:
        fit=np.load(root/f'full{s}.npz')
        old=np.load(prior/f'powerfit{s}.npz')
        for name in ['forces','h','cov']:
            arr=fit[name][:,k] if name=='forces' else fit[name][np.ix_(k,k)]
            np.testing.assert_allclose(arr,old[name],atol=2e-8,rtol=1e-9)
    np.testing.assert_allclose(m['repeat'][k],np.load(prior/'power.npz')['both'],atol=1e-14)
    trial=dict(linear=solve(z,17,.01,'moment'),free=solve(z,17,.01),
               static=solve(z,17,.01,'static'),wide=solve(z,38,.01,'moment'),
               simple=shape(z,1,4,.0025),rounded=basis(z,1,4)@np.array([-2.,.25]),
               smooth=shape(z,4,4,.0025),mixed=shape(z,4,4,.005,2),
               one=radial(z,1,4,'moment'),refreshed=solve(moments('next'),17,.01,'moment'))
    for tag,r in trial.items():np.testing.assert_allclose(m[tag],r,atol=1.e-9,rtol=1.e-9)
    for name,n in [('linear',17),('wide',38),('one',17),('refreshed',17)]:
        _,_,c,S,K,L=moments('next') if name=='refreshed' else z
        a,p=np.split(m[name],2)
        residual=c[:n,:n]@(a-p)[:n]/2+K[:n,:n]@(p/L)[:n]
        np.testing.assert_allclose(residual,0,atol=1.e-10)
    assert np.max(abs(np.load(root/'match.npz')['residual_match']))<1e-10
    for tag in ('match','energy'):
        np.testing.assert_array_equal(m[tag][76:],m['linear'][76:])
    for b in [310052,685120]:
        ref=dict(np.load(states/f'scaled_{b}.npz'))
        for tag in tags:
            w=dict(np.load(root/f'states/{tag}_{b}.npz'))
            t=np.r_[w.pop('power_delta'),w.pop('power_flow')]
            np.testing.assert_array_equal(t,m[tag][k])
            assert abs(t[17:]).sum()/3<.65
            assert w.keys()==ref.keys()
            for key in w:np.testing.assert_array_equal(w[key],ref[key])
    print('Training solutions, linear response constraints and all 18 exports verified.')
if __name__=='__main__':verify()
