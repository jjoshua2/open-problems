"""Test whether a small, translation-invariant amplitude model can capture the gain.
These are post-hoc diagnostics. Train on 701 alone. No test-time local energy."""
from analyze import signed, paired,save
import numpy as np
def features(X,ly):
    s=X.reshape(*X.shape[:-1],6,ly)
    u=(s&1).astype(float); d=(s>>1).astype(float)
    q=u+d-1; z=u-d; p=q*q
    def add(a):return a.sum((-1,-2))
    f=[add(p)]
    for v in (q,z,p):
        for dx,dy in [(0,1),(1,0),(0,2),(2,0)]:
            f.append(add(v*np.roll(v,(dx,dy),(-2,-1))))
        f.append(add(v*(np.roll(np.roll(v,1,-2),1,-1)+np.roll(np.roll(v,1,-2),-1,-1))))
    # Local diagonal stencil terms beyond bond counts.
    def nn(v):return sum(np.roll(v,b,k) for k in (-1,-2) for b in (-1,1))
    for v in (q,z,p):
        r=nn(v)
        f.extend([add((r*r)*w) for w in (p,q)])
    f.extend([add(z*nn(z)*nn(w)) for w in (q,p)])
    return np.stack(f,-1)/np.sqrt(6*ly)
def rows(z,ly,seed):
    name=f'{ly}_{seed}'
    X=z[name+'_x_X']; rows=z[name+'_edge_rows']; stride=int(z[name+'_edge_stride'])
    m=z[name+'_edge_m'];j=(rows,np.arange(X.shape[1]))
    y=X[j].copy()
    for q in [2,3]:
        k=np.indices(rows.shape)
        y[k[0],k[1],m[...,q]]^=m[...,4].astype(np.int8)
    o=z[name+'_edge_o']
    l,s,e,w=signed(z[name+'_o'][...,:o.shape[2],:])
    q,t,h,_=signed(o)
    r=np.exp(-abs(l[j]-q))
    coeff=stride*w[j]*m[...,0]/(6*ly)*m[...,1]*s[j]*t*r/(1+r*r)
    return features(X,ly),features(y,ly),w,e,j,coeff
def fit(X,Y,w,e,j,c):
    L=w.sum(); p=w/L
    mu=np.einsum('ij,ijk->k',p,X)
    X=X-mu;Y=Y-mu
    scale=np.sqrt(np.einsum('ij,ijk->k',p,X*X)).clip(min=1.e-6)
    X=X/scale;Y=Y/scale
    D=X[j]-Y
    u=e-(p*e).sum()
    grad=np.einsum('ij,ijk->k',p*u,X)
    def quad(x,v):return np.einsum('ij,ijk,ijl->kl',v,x,x)
    cov=quad(X,p)
    R=quad(D,abs(c)/L)+quad(X,p*abs(u))
    # Use a nonnegative upper estimate for curvature, stabilize correlated features,
    # and cap the rms fractional amplitude change at 3% in the training distribution.
    A=R+.3*R.trace()/len(mu)*np.eye(len(mu))
    b=np.linalg.solve(A,grad)
    b/=max(1,np.sqrt(b@cov@b)/.03)
    return mu,scale,b
def calc(par,X,Y,w,e,j,c):
    mu,scale,b=par
    f=lambda v:1-.1*np.tanh(((v-mu)/scale)@b/.1)
    a=f(X)
    cost=np.zeros_like(w)
    cost[j]=c*(f(Y)-a[j])**2
    return np.stack([w*e,w,w*e*a*a+cost,w*a*a,abs(cost),cost],-1)
if __name__=='__main__':
    z=dict(np.load('runs.npz',allow_pickle=False))
    out=[]
    for ly in [16,32]:
        data=[rows(z,ly,seed) for seed in [701,735,791]]
        par=fit(*data[0])
        estimates=[calc(par,*d) for d in data]
        for seed,mat in zip([701,735,791,'holdout'],estimates+[np.concatenate(estimates[1:],axis=1)]):
            res=paired(mat)
            out.append(dict(ly=ly,seed=seed,**res))
            print(ly,seed,'delta',res['delta']*1e6,res['delta_se']*1e6)
    save('cheap.csv',out)
