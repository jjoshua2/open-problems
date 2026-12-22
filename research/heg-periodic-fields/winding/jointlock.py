"""Optimize the spin Jacobian after analytically eliminating the first Bragg shell."""
from lock import *
from scipy.optimize import minimize
def one(x,cell,q,t):
    a,J=basis(x,cell,q,t[:-2],(1,))
    return np.einsum('i,nij->nj',t[-2:],a),np.einsum('i,nijk->njk',t[-2:],J)
def train1():
    t=getlock()[:-5];n,cell,q=geom('WCfm32')
    x=bank('raceWCfm32')[:8,::112,7:].reshape(-1,n*2)
    def stats(t):
        _,J=basis(x,cell,q,t,(1,))
        J=J.reshape(len(x),2,-1)
        Q=(J@J.transpose(0,2,1)).mean(0)/(n*(q@q))
        lam=-Q[0,1]/Q[1,1]
        return Q[0,0]+lam*Q[0,1],lam
    start=stats(t)
    r=minimize(lambda t:stats(t)[0],t,method='L-BFGS-B',bounds=[(-1,1)]*len(t),options={'maxiter':36,'ftol':1.e-8})
    loss,lam=stats(r.x);p=np.r_[r.x,1.,lam]
    print(start,loss,p,flush=True)
    y=bank('raceWCfm32')[8:,::28,7:].reshape(-1,n*2)
    def test(x):
        a,g=one(x,cell,q,p);return np.sum(g*g)/(len(x)*n*(q@q))
    v=y[0];h=1.e-5*np.eye(128);a,g=one(v[None],cell,q,p)
    u,w=np.split(one(np.r_[v+h,v-h],cell,q,p)[0],2)
    fd=abs((u-w)/2.e-5-g[0].T).max();assert fd<1e-6
    hold=np.mean([test(y[i:i+16]) for i in range(0,len(y),16)])
    store('train1',dict(start=start,loss=loss,held=hold,p=p,fd=fd,nfev=r.nfev))
if __name__=='__main__':
    if not sys.argv[1:]:train1()
    for k in sys.argv[1:]:
        run(k,np.array(readout('train1')['p']),'joint',one)
