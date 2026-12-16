# SPDX-License-Identifier: Apache-2.0
"""Minimize the larger of the empirical log second moments at the two endpoints."""
from arc_bridge import *
import arc_bridge as br
def equilibrium():
    f,x=features_for('far')
    f=f[:,:9]
    s=f.std(0)
    A=(f-f.mean(0))/s
    z=np.load(root/'far_arms.npz')
    arms=['16_old','24_fit','32_fit']
    Y={key:x+z[key][:,:,0].ravel()/2 for key in arms}
    def value(b,y):
        a=A@b
        l,r=2*(a-x),2*(2*y-a-x)
        return logsumexp(l)+logsumexp(r)-2*logsumexp(2*(y-x)),2*((softmax(l)-softmax(r))@A)
    def condition(b):
        return [value(b[:-1],Y[k]) for k in arms[::2]]
    cons=dict(type='ineq',fun=lambda b:np.array([b[-1]-v for v,g in condition(b)]),
              jac=lambda b:np.array([np.r_[-g,1.] for v,g in condition(b)]))
    res=minimize(lambda b:b[-1],np.r_[np.zeros(9),10.],jac=lambda b:np.eye(10)[-1],method='SLSQP',
                 bounds=[(None,None)]*8+[(-s[8],0.),(None,None)],constraints=cons,
                 options=dict(ftol=1e-11,maxiter=500))
    assert res.success,res.message
    b=res.x[:-1]
    (u,g),(v,h)=condition(res.x)
    w=-(g-h)@h/((g-h)@(g-h))
    assert 0<w<1 and abs(u-v)<1e-6 and np.linalg.norm(w*g+(1-w)*h)<1e-4
    d=locked('far')
    d.update(proposal=b[:8]/s[:8],cap_shift=b[8]/s[8],mix=w,
             ess={k:np.exp(-value(b,y)[0]) for k,y in Y.items()})
    return d
if __name__=='__main__':
    if sys.argv[1]=='lock':save(root/'balance_lock.json',equilibrium())
    elif sys.argv[1]=='sample':br.sample('balance',1781900)
    else:
        z=br.bridge('balance')
        np.savez_compressed(root/'balance_arms.npz',**z)
        save(root/'balance_results.json',report('balance',z))
