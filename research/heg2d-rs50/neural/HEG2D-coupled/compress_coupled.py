# SPDX-License-Identifier: Apache-2.0
"""Project the amplitude onto a negative square of one weighted charge field."""
from train_coupled import *
from eval_coupled import config
from scipy.optimize import minimize
def projections(v):
    i,j=np.triu_indices(6)
    L=np.zeros((27,7))
    L[:6,:6]=np.eye(6)
    L[6:,6]=(2-(i==j).astype(int))*v[i]*v[j]
    return L
def project(z,L):
    l,F,e,h,Q=z
    return l,F@L,e,h@L,L.T@(Q@L)
def rank(theta):
    i,j=np.triu_indices(6)
    v=theta[6:]
    return projections(v)@np.r_[theta[:6],-1.]
def train_rank(zs,theta):
    def fn(t):
        a=rank(t)
        f,g=zip(*(objective(a,z) for z in zs))
        grad=np.mean(g,0)+.08*a
        R=np.zeros((6,6))
        R[np.triu_indices(6)]=grad[6:]
        R=2*(R+R.T)-2*np.diag(np.diag(R))
        return np.mean(f)+.04*a@a, np.r_[grad[:6],-2*R@t[6:]]
    fit=minimize(fn,theta,jac=True,method='BFGS',tol=1e-5)
    assert np.linalg.norm(fit.jac)<1e-3
    return fit.x
def run(pool):
    d=config('moderate')
    p=np.array(d['p'])
    zs=list(batches(pool,train,2,p,d['n'],'charge'))
    ids=basis('charge')
    A=np.array(d['pars']['all']['a'])[ids]
    Q=np.zeros((6,6));Q[np.triu_indices(6)]=A[6:];Q=(Q+Q.T)/2
    w,U=np.linalg.eigh(Q)
    vec=U[:,0]*np.sqrt(-w[0])
    pars={}
    for name,v in [('single',[1,1,1,.5,0,0]),('motion',p[:6]),('spectrum',vec),('rank',None)]:
        if v is None:
            theta=train_rank(zs,np.r_[A[:6],vec])
            a=rank(theta)
            field=theta[6:]
            c=-1.
        else:
            field=np.array(v)
            L=projections(field)
            t=opt([project(z,L) for z in zs],.04)
            a=L@t
            c=t[-1]
        full=np.zeros(P)
        full[ids]=a
        scores=[score(z,a,s,2) for z,s in zip(zs,train)]
        pars[name]=dict(a=full.tolist(),field=field.tolist(),weight=float(c),scores=scores)
        print(name,np.round(np.mean(scores,0),4),np.round(field,3),round(c,3),np.round(a[:6],3),flush=True)
    alt=opt(zs,.001)
    full=np.zeros(P);full[ids]=alt
    pars['weak']=dict(a=full.tolist(),scores=[score(z,alt,s,2) for s,z in zip(train,zs)])
    d['pars']=pars
    (here/'compressed.json').write_text(json.dumps(d,indent=2))
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:run(pool)
