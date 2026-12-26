"""Zero-mean controls for filtered edge sampling. Does not change the state."""
import numpy as np
from analyze import save
from extra import meta
from joint import kernel,project,STATES,REF,contrast,local

def controls(x,y,r,m,Vx,Vy,L,shifts,alpha,tau,ref):
    k=kernel(x,y,r,m,L/6,shifts,'degree')
    w,e,h,j,q=k
    a,_,n=project(x,shifts)
    b,_,t=project(y,shifts)
    wy=b*b
    # Probabilities of oriented edge (x,y) and (y,x) conditional on its unordered pair.
    logp=2*n[j]-np.log(m[...,0,None])
    logq=2*t-np.log(m[...,5,None])
    py=np.exp(logq-np.logaddexp(logp,logq))
    g=lambda E:np.tanh((E-ref)*L/tau)
    u,v=g(e),g(h)
    F=1-alpha*u; G=1-alpha*v
    s=len(x)//len(y)
    # Joint signed edge before controls. Keep untouched rows.
    raw=local(k,L/6,alpha,tau,ref)[...,:2]
    rb=raw.copy()
    def mix(X,Y):return X+py*(Y-X)
    for i,(X,Y) in enumerate([(w*e*F**2,wy*h*G**2),(w*F**2,wy*G**2)]):
        rb[...,i][j]+=(py*(Y-X[j])).sum(-1)
    # Controls add to numerator, vanish by the sum over neighbors.
    # These are on the selected endpoints only. 'q' includes the stride.
    tx=w*(Vx[...,None]-e)
    ty=wy*(Vy[...,None]-h)
    z=[]
    for ax,ay in [(np.ones_like(u),np.ones_like(v)),(u,v),(u*u,v*v),(u**4,v**4)]:
        out=np.zeros(x.shape[:2])
        out[j]=(q*(ax[j]+ay)-s*mix(tx[j]*ax[j],ty*ay)).sum(-1)
        z.append(out)
    return raw,rb,np.stack(z,-1)*alpha**2

def matrices(ly,seed,shifts,alpha,tau):
    x,y,r,m=meta(ly,seed)
    def conf(k):
        if k==933:return np.load(f'{ly}_933_fresh.npz')['X']
        return np.load('runs.npz')[f'{ly}_{k}_x_X']
    X=np.concatenate([conf(t) for t in seed],1) if isinstance(seed,tuple) else conf(seed)
    Y=X[r,np.arange(r.shape[1])].copy()
    for i in [2,3]:
        Y[(*np.indices(r.shape),m[...,i])]^=m[...,4].astype(np.int8)
    V=lambda c:np.sum(c==3,-1)*8/(6*ly)
    args=(x,y,r,m,V(X),V(Y),ly*6)
    raw,rb,z=controls(*args,shifts,alpha,tau,REF[ly])
    pr,prb,_=controls(*args,STATES['eight' if ly==16 else 'one'],0.,tau,REF[ly])
    original=local(kernel(x,y,r,m,ly,shifts),ly,alpha,tau)
    return original[...,:2],raw,rb,z,pr,prb

def fit(data):
    _,_,r,z,_,p=data
    def influence(r):
        a,b=r.sum((0,1))
        return r[...,0]-a/b*r[...,1]
    Y=influence(r)-r[...,1].sum()/p[...,1].sum()*influence(p)
    X=z.reshape(-1,z.shape[-1])
    X=X-X.mean(0)
    cov=X.T@X
    return np.linalg.solve(cov+.1*np.diag(cov.diagonal()),X.T@Y.ravel())

def evaluate(ly,name,shifts,alpha,tau):
    train=matrices(ly,(735,791),shifts,alpha,tau)
    b=fit(train)
    results=[]
    for name2,arrays in [('735+791',train),('933',matrices(ly,933,shifts,alpha,tau))]:
        orig,raw,rb,z,pr,prb=arrays
        def adjusted(b):
            q=rb.copy()
            q[...,0]-=z@b
            return q
        for tag,t,p in [('original',orig,pr),('degree',raw,pr),('both',rb,prb),
                ('cross',adjusted([0,0,1,0]),prb),('fit',adjusted(b),prb)]:
            d,se,worst=contrast((1,t),(-1,p))
            results.append(dict(ly=ly,state=name,a=alpha,tau=tau,seed=name2,estimator=tag,delta=d,se=se,
                worst_delete=worst,**{'fit'+str(i):x for i,x in enumerate(b)}))
        print(ly,name,alpha,tau,name2,*(str(round(q['delta']*1e6))+'('+str(round(q['se']*1.e6))+')' for q in results[-5:]))
    return results

if __name__=='__main__':
    out=[]
    for ly,tag in [(16,'eight'),(16,'even'),(32,'two'),(32,'eight')]:
        for a,tau in [(.06,1.5),(.12,1.5),(.12,3.)]:
            out.extend(evaluate(ly,tag,STATES[tag],a,tau))
    save('edge_control.csv',out)
