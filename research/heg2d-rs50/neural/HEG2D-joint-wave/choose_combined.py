# SPDX-License-Identifier: Apache-2.0
"""Freeze a 24-variable joint fit and independent controls using only fit-set moments."""
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
out=Path('combined')
def choose():
    archives=[np.load(out/f'fit{s}.npz') for s in range(642817,642821)]
    f,h,c=[np.mean([a[k] for a in archives],0) for k in ['forces','h','cov']]
    f=f.mean(0)
    r=h+.15*np.diag(h.diagonal())+20*c
    assert np.linalg.eigvalsh(r)[0]>0
    frozen=Path('flow/frozen.npz')
    if not frozen.is_file():frozen=Path('../HEG2D-wave-backflow/flow/frozen.npz')
    old=np.load(frozen)['full']
    np.testing.assert_allclose(old,-np.linalg.solve(r[12:,12:],f[12:]),atol=1e-9)
    a0=-np.linalg.solve(r[:12,:12],f[:12])
    adjusted=-np.linalg.solve(r[:12,:12],f[:12]+r[:12,12:]@old)
    j=-np.linalg.solve(r,f)
    print('free joint',j,abs(j[12:]).sum())
    # Keep the same inverse bound and same number of steps as the original.
    if abs(j[12:]).sum()>5.75:
        lift=np.column_stack([np.eye(24),-np.eye(24)[:,12:]])
        def obj(z):
            x=lift@z
            return x@(f+.5*r@x), lift.T@(f+r@x)
        res=minimize(obj,np.zeros(36),method="SLSQP",jac=True,bounds=[(None,None)]*12+[(0,None)]*24,
                     constraints=[dict(type='ineq',fun=lambda z:5.75-z[12:].sum())],
                     options=dict(ftol=1.e-12,maxiter=800))
        assert res.success,res.message
        j=lift@res.x
    zero=old*0
    models=dict(previous=np.r_[zero,old],amplitude=np.r_[a0,zero],separate=np.r_[a0,old],conditional=np.r_[adjusted,old],joint=j)
    for tag,p in models.items():
        sd=np.sqrt(p@c@p)
        print(tag, 'rms',sd,'bound',abs(p[12:]).sum()/12,'predicted',p@(f+.5*h@p))
        assert abs(p[12:]).sum()/12<.48 and sd<.4
    if (out/'models.npz').exists():
        prior=dict(np.load(out/'models.npz'))
        for tag,p in models.items():np.testing.assert_allclose(prior[tag],p,atol=1e-6)
    else:np.savez(out/'models.npz',**models)
if __name__=='__main__':choose()
