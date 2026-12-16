# SPDX-License-Identifier: Apache-2.0
"""Globally nonnegative response in the eigenvalues of the displacement derivative."""
from transfer import *
from scipy.optimize import minimize
def polynomial(x):
    p,a,b,c=x
    val=p*P+(.05+a*a)*Q+2*a*b*C+(b*b+2*a*c)*M2+2*b*c*M3+c*c*M4
    J=np.stack([P,2*(a*Q+b*C+c*M2),2*(a*C+b*M2+c*M3),2*(a*M2+b*M3+c*M4)])
    return val,J
def rational(x):
    p,a,b,c=x
    val=p*P+.05*Q+a*a*R0+2*a*b*R1+(b*b+c*c)*(Q-R0)/16
    J=np.stack([P,2*a*R0+2*b*R1,2*a*R1+2*b*(Q-R0)/16,2*c*(Q-R0)/16])
    return val,J
def solve(rows,f):
    K=np.mean([r[-1].mean((0,1)) for r in rows],axis=0)
    baseline=np.mean([objective(r,reference)[0] for r in rows])
    def cost(x):
        a,J=f(x)
        es,gs=zip(*(objective(r,a) for r in rows))
        h=a-reference
        return np.mean(es)-baseline+.01*h@K@h,J@(np.mean(gs,axis=0)+.02*K@h)
    starts=[[1.,np.sqrt(.95),0.,4*np.sqrt(.95) if f is rational else 0.],[2.,.2,4.,0.],[1.,.6,-2.,0.]]
    res=[minimize(cost,x,jac=True,method='L-BFGS-B',bounds=[(.05,6.),(-5.,5.),(-25.,25.),(-80.,80.)],options=dict(gtol=1.e-7,ftol=1.e-13)) for x in starts]
    best=min(res,key=lambda e:e.fun)
    assert best.success
    return best.x, f(best.x)[0]
def positive():
    rows=[load(k)[1][1] for k in train]
    return {f.__name__:solve(rows,f) for f in [polynomial,rational]}
if __name__=='__main__':
    pars=positive()
    for k,(v,a) in pars.items():print(k,v,a)
    for s in train+test+prior:
        base,(_,r)=load(s)
        out=summarize(dict(base=base,reference=evaluate(r,reference),**{k:evaluate(r,a) for k,(_,a) in pars.items()}),'reference')
        print(s,*['%s %+.2f±%.2f [%+.2f±%.2f]'%(k,*out[k]['base'],*out[k]['vs_control']) for k in pars])
