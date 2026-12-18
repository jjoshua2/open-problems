"""Optimize total or residual log amplitudes on B with exact kinetic cost."""
from bank import *
from scipy.optimize import minimize
b=np.r_[np.zeros(44),-1.,-1.]
def fitone(d,kind,cap,reg,idx=None):
    F,Q,e=d
    e=e-e.mean()
    m=F.mean(0);X=F-m
    K=Q.mean(0)
    R=reg*np.diag(K.diagonal())
    start=b if kind=='tie' else np.zeros(46)
    if idx is None:idx=np.arange(46 if kind=='free' else 44)
    M=np.eye(46)[:,idx]
    U=M@np.linalg.inv(np.linalg.cholesky(M.T@(K+R)@M).T)
    off=b if kind=='total' else np.zeros(46)
    qb=Q@off
    fb=X@off
    def loss(z):
        c=start+U@z
        t=X@c;h=1+(t/cap)**6;p=h**(-7/6)
        dp=-7*p*(t/cap)**5/(cap*h)
        w=np.exp(2*(t*h**(-1/6)+fb));w/=w.sum()
        D=(Q@c)*p[:,None]+qb
        Dc=D@c
        E=e+p*Dc+D@off
        J=w@E
        g=X.T@(w*(p*(E-J)+dp*Dc))+D.T@(w*p)
        return J+c@R@c,2*(U.T@(g+R@c))
    res=minimize(loss,np.zeros(len(idx)),jac=True,method='BFGS',tol=1e-5,options={'maxiter':90})
    c=start+U@res.x
    return dict(v=np.r_[c,-m@c].tolist(),kind=kind,cap=cap,reg=reg,jac=abs(res.jac).max(),loss=res.fun)
def get(d,model):
    F,Q,e=d
    c=np.asarray(model['v'])
    t=F@c[:-1]+c[-1]
    h=1+(t/model['cap'])**6
    v=t*h**(-1/6)
    T=c[:-1]*h[:,None]**(-7/6)
    if model['kind']=='total':
        T+=b;v+=F@b
    cost=np.einsum('ij,ijk,ik->i',T,Q,T,optimize=False)
    w=np.exp(2*(v-v.max()))
    return np.stack([w,w*(e+cost)],1).reshape(16,1024,2),float(w.mean()**2/(w@w/len(w)))
def avg(w):return w[...,1]/w[...,0]
def pair(u,v):
    def est(d):
        s=d.sum(0);return avg(s),avg(s-d)
    x,y=est(u.sum(1));z,t=est(v.sum(1))
    return [x-z,(y-t).std()*np.sqrt(len(y)-1)]
def screen(r,models):
    d=load(r,16)
    ref=np.stack([np.ones(16384),d[2]],1).reshape(16,1024,2)
    out={}
    for name,m in models.items():
        u,ess=get(d,m)
        if name=='free':a=u
        vals=dict(baseline=pair(ref,u),over_free=pair(a,u),ess=ess)
        out[name]=vals
        print(r,name,np.round([*vals['baseline'],*vals['over_free'],ess,m.get('jac',0)],4),flush=True)
    return out
def train(r):
    d=load(r)
    models={name:fitone(d,k,cap,reg) for name,k,cap,reg in [
        ('free','free',1.5,.001),('tight','free',1.5,.00001),('tie','tie',1.5,.001),
        ('wide','tie',3,.001),('one','total',1.5,.001),('one3','total',3,.001),
        ('one6','total',6,.001),('one6tight','total',6,.00001)]}
    record(f'models{r}',models)
    record(f'screen{r}',screen(r,models))
def models(r):return json.load(open(dest/f'models{r}.json'))
if __name__=='__main__':
    for r in sys.argv[1:]:train(int(r))
