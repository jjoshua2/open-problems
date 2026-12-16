# SPDX-License-Identifier: Apache-2.0
"""Single constrained quadratic estimate at a common reference, in (P,Q,R0,R1) order."""
import numpy as np
from scipy.optimize import minimize
from equations import evaluate,weights
reference=np.array([1.,1.,0.,0.])
spectral=np.array([5/3,1.,-.75,4.])
def reciprocal(rs):
    p=1+rs/20
    return np.array([p,1/p,0.,0.])

def matrix(a):
    p,q,r,s=a
    return np.array([[q+r,s/8],[s/8,q]])

def moments(row):
    y=evaluate(row,reference)
    F,M,K=row[2:]
    w=weights(y[:,:,0])
    def avg(x):return np.einsum('ij,ij...->...',w,x)
    centered=F-avg(F)
    g=avg(2*(y[:,:,1]-avg(y[:,:,1]))[:,:,None]*centered+M+2*K@reference)
    return g,avg(K),np.einsum('ij,ija,ijb->ab',w,centered,centered)

def solve(row,basic=False):
    g,b,cov=moments(row)
    h=b+.01*np.diag(b.diagonal())
    def obj(x):
        d=x-reference
        return g@d+d@h@d,g+2*h@d
    def constraint(x):
        _,q,r,s=x
        return np.array([q+r,q*(q+r)-(s/8)**2,5-q-r,(5-q)*(5-q-r)-(s/8)**2])
    def jac(x):
        _,q,r,s=x
        return np.array([[0,1,1,0],[0,2*q+r,q,-s/32],[0,-1,-1,0],[0,2*q+r-10,q-5,-s/32]])
    bounds=[(0.,5.),(0.,5.)]+([(0.,0.)]*2 if basic else [(-5.,5.),(-20.,20.)])
    # The cone has a singular vertex. Test the analytic vertex candidate too.
    vertex=np.zeros(4)
    vertex[0]=np.clip(-(g-2*h@reference)[0]/(2*h[0,0]),0.,5.)
    best=vertex
    grad=obj(vertex)[1]
    dual=np.array([[grad[2],4*grad[3]],[4*grad[3],grad[1]-grad[2]]])
    if (grad[1] if basic else np.linalg.eigvalsh(dual).min()) < -1.e-9:
        scale=max(1.,abs(g).max())
        def fun(x):
            f,v=obj(x)
            return f/scale,v/scale
        result=minimize(fun,reference,jac=True,method='SLSQP',bounds=bounds,
                        constraints=[dict(type='ineq',fun=constraint,jac=jac)],
                        options=dict(ftol=1.e-12,maxiter=400))
        assert result.success,result.message
        if obj(result.x)[0]<obj(best)[0]:best=result.x
    vals,U=np.linalg.eigh(matrix(best))
    B=(U*np.clip(vals,0.,5.))@U.T
    best=np.array([best[0],B[1,1],B[0,0]-B[1,1],8*B[0,1]])
    d=best-reference
    rms=np.sqrt(max(0.,d@cov@d))
    return reference+d*min(1.,.5/max(rms,1.e-12))
