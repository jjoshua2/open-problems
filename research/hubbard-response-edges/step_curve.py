"""Fit the bounded step on older orbits. Replay on independent direct draws."""
import numpy as np
from scipy.optimize import minimize
from analyze import paired,save
from joint import data,kernel,REF,contrast,cost
from direct_stats import parts,ingredients,evaluate
import sys

# Shared h(q) with q in units of total t times sqrt(96 / sites). Flat beyond 10.
KNOTS=np.array([0,.5,1.,1.5,2.,3.,4.,6.,10.])
def basis(e,ly):
    v=(e-REF[ly])*np.sqrt(96*6*ly)
    return -np.sign(v)[...,None]*np.clip((abs(v)[...,None]-KNOTS[:-1])/np.diff(KNOTS),0.,1.)

def objective(ly):
    x,y,r,m=data(ly,(735,791,933,1619 if ly==16 else 1613))
    K=kernel(x,y,r,m,ly,range(8) if ly==16 else {0:1.,1:np.sqrt(2.),2:1.})
    w,e,h,j,edge=K
    b=basis(e,ly)
    t=b[j]-basis(h,ly)
    G=b.reshape(-1,b.shape[-1])
    Y=t.reshape(-1,t.shape[-1])
    a=(w*(e-np.sum(w*e)/w.sum())).ravel()
    def quadratic(W,v):
        return W.T@(v.ravel()[:,None]*W)
    P=np.stack([quadratic(G,a),quadratic(Y,edge),quadratic(Y,abs(edge))])/w.sum()
    linear=G.T@a/w.sum()
    for c in [np.full(G.shape[1],.025),np.arange(1,G.shape[1]+1)*.004]:
        z=cost(K,1+b@c,1+basis(h,ly)@c).sum((0,1))
        target=(z[0]-z[1]*(w*e).sum()/w.sum())/w.sum()
        assert abs(target-2*c@linear-c@(P[0]+P[1])@c)<1.e-11
    return P,linear

def fit():
    runs=[objective(n) for n in (16,32)]
    matrices=np.stack([r[0] for r in runs]).mean(0)
    g=np.stack([r[1] for r in runs]).mean(0)
    for name,u in [('mixed',.5),('absolute',1.),('signed',0.)]:
        H=matrices[0]+u*matrices[2]+(1-u)*matrices[1]+.002*np.eye(len(g))
        start=np.full(len(g),.01)
        sol=minimize(lambda c:1.e4*(c@H@c+2*c@g),start,jac=lambda c:2.e4*(H@c+g),
                 bounds=[(0.,.24)]*len(g),method='SLSQP',
                 constraints=[dict(type='ineq',fun=lambda c:.24-c.sum(),jac=lambda c:-np.ones_like(c))],
                 options=dict(ftol=1.e-11,maxiter=500))
        assert sol.success and sol.x.sum()<=.24000001 and min(sol.x)>=0
        print(name,'min eigenvalue',np.linalg.eigvalsh(H)[0],'cumulative',sol.x.cumsum().round(5))
        for i,(lo,hi) in enumerate(zip(KNOTS,KNOTS[1:])):
            yield dict(fit=name,lo=lo,hi=hi,increment=sol.x[i])

def replay(ly,curves):
    d=parts(ly)
    A=ingredients(ly,d)
    e,h,_,_=A
    def baseline(a):
        f=lambda v:1-a*np.tanh((v-REF[ly])*6*ly/1.5)
        return evaluate(A,f(e),f(h))
    def candidate(c):
        return evaluate(A,1+basis(e,ly)@c,1+basis(h,ly)@c)
    for name in ['mixed','absolute','signed']:
        z=candidate([float(r['increment']) for r in curves if r['fit']==name])
        out=dict(ly=ly,fit=name,**paired(z))
        for a in [.06,.12]:
            tag='vs'+str(a)[2:]
            delta,se,worst=contrast((1,z[...,2:]),(-1,baseline(a)[...,2:]))
            out.update({tag:delta,tag+'_se':se,tag+'_worst':worst})
        print(ly,name,'gain, gain vs .06, abs, 1e-6',
              np.round(np.array([-out['delta'],out['delta_se'],-out['vs06'],out['vs06_se'],
                                 -out['unsigned_delta'],out['unsigned_se']])*1.e6,2))
        yield out

if __name__=='__main__':
    import csv
    if sys.argv[1]=='fit':
        save('step_coeff.csv',list(fit()))
    elif sys.argv[1]=='check':
        with open('step_coeff.csv') as f:curves=list(csv.DictReader(f))
        save('step_test.csv',[z for n in (16,32) for z in replay(n,curves)])
    else:raise ValueError(sys.argv[1])
