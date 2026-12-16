# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import numpy as np
P,Q,C,M2,M3,M4,R0,R1=np.eye(8)
reference=P+Q
rounded=2*P+6*C
def unpack(z):
    K=np.empty((*z.shape[:2],8,8))
    i,j=np.triu_indices(8)
    K[:,:,i,j]=K[:,:,j,i]=z[:,:,18:]
    return z[:,:,0],z[:,:,1],z[:,:,2:10],z[:,:,10:18],K
def evaluate(row,a):
    l,e,F,M,K=row
    return np.stack([l+2*F@a,e+M@a+(K@a)@a],axis=-1)

def weights(l):
    v=np.exp(l-l.max())
    return v/v.sum()

def stats(y):
    w=weights(y[:,:,0])
    e=y[:,:,1]
    m=(w*e).sum()
    mass=w.sum(1)
    return m,w.size*w*(e-m),(m-(w*e).sum(1))/(1-mass),1/(w.size*(w*w).sum()),w.max(),mass.max()
def contrast(a,b):
    """Energy saved by a compared with b."""
    z=b[1]-a[1]
    def se(x):return x.std(ddof=1)/np.sqrt(x.size)
    loo=b[2]-a[2]
    err=max((len(loo)-1)*se(loo),*(se(z.reshape(-1,h).mean(1)) for h in (5,10,20,40,80) if h<=z.shape[1]))
    return [float(b[0]-a[0]),float(err)]

def load(label,sl=slice(None)):
    d=np.load(f'archive/{label}.npz')
    return d['base'][sl],[unpack(d['z'][sl,:,i]) for i in (0,1)]

def objective(row,a):
    y=evaluate(row,a)
    w=weights(y[:,:,0])
    e=y[:,:,1]
    m=(w*e).sum()
    F,M,K=row[2:]
    g=np.einsum('ij,ijk->k',w,2*(e-m)[:,:,None]*F+M+2*K@a)
    return m,g

def fit(rows,ids):
    from scipy.optimize import minimize
    U=np.eye(8)[ids].T
    K=U.T@np.mean([r[-1].mean((0,1)) for r in rows],axis=0)@U
    D=K.diagonal()**-.5
    v,V=np.linalg.eigh(D[:,None]*K*D)
    assert v.min()>1.e-8
    B=U@(D[:,None]*V/np.sqrt(v))
    base=np.mean([objective(r,reference)[0] for r in rows])
    def fun(x):
        a=reference+B@x
        es,gs=zip(*(objective(r,a) for r in rows))
        return np.mean(es)-base+.01*(x@x),B.T@np.mean(gs,axis=0)+.02*x
    sol=minimize(fun,np.zeros(len(ids)),method='L-BFGS-B',jac=True,bounds=[(-10.,10.)]*len(ids),
                 options=dict(maxiter=150,ftol=1e-11,gtol=1e-6))
    assert np.linalg.norm(sol.jac)<.002 and max(abs(sol.x))<9.99,sol.message
    return reference+B@sol.x

def response(row,ids,start=reference):
    """One regularized kinetic-metric step at fixed map, limited in log-amplitude RMS."""
    U=np.eye(8)[ids].T
    _,g=objective(row,start)
    w=weights(evaluate(row,start)[:,:,0])
    K=U.T@np.einsum('ij,ijkl->kl',w,row[-1])@U
    change=-.5*U@np.linalg.solve(K+.01*np.diag(K.diagonal()),U.T@g)
    f=row[2]@change
    rms=np.sqrt((w*(f-(w*f).sum())**2).sum())
    return start+min(1.,.35/max(rms,1.e-14))*change

def choose(base,rows,ids):
    states=[]
    for j,r in enumerate(rows):
        a=response(r,ids)
        test=stats(evaluate(r,a))
        delta,se=contrast(test,stats(base))
        states.append((delta-se if test[3]>.1 else -1e99,j,a,delta,se))
    score,j,a,delta,se=max(states,key=lambda s:s[0])
    return dict(duration=[.5,1.][j] if score>0 else 0.,coefficients=a.tolist(),
                pilot=[[t[3],t[4]] for t in states])

def apply_choice(choice,base,rows):
    d=choice['duration']
    return base if not d else evaluate(rows[0 if d==.5 else 1],np.array(choice['coefficients']))
