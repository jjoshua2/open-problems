from measure import *
def explicit(x,d,n,tri):
    L=lattice(2,'crystal')[1] if tri else np.eye(d)*(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    y=x.reshape(n,d)@np.linalg.inv(L)
    z=y[:,None]-y[None];z-=np.rint(z)
    v=z@L/3;t=(v*v).sum(2)
    w=np.maximum(0.,1-t)**3
    np.fill_diagonal(w,0)
    s=np.where(np.arange(n)<n//2,1.,-1.);s=s[:,None]*s
    Q=[(sg*w*(t-.42)**i).sum()/2 for sg in (1,s) for i in range(5)]
    z=np.zeros((4,4,4))
    for i in range(n):
        j=np.where(w[i]>0)[0];x=v[i,j];r=t[i,j];p=x@x.T;u=np.outer(r,r)
        f=np.array([a*w[i,j]*(r-.42)**k for a in (1,s[i,j]) for k in (0,1)])
        for l,b in enumerate([np.ones_like(p),p,p*p-u/d,p**3-3*p*u/(d+2)]):
            np.fill_diagonal(b,0.)
            z[l]+=f@b@f.T
    return np.r_[Q,z[:,*np.tril_indices(4)].ravel()]
def check(tag):
    y,d,n,t,r=info(tag);x=y[0,4,7:];q=calc(x,d,n,t)[0]
    h=2.e-5
    z=calc(np.r_[x+h*np.eye(n*d),x-h*np.eye(n*d)],d,n,t)
    delta=np.max(abs((z[:n*d,:,0]-z[n*d:,:,0])/(2*h)-q[:,1:].T))
    diff=np.max(abs(q[:,0]-explicit(x,d,n,t)))
    assert delta<1.e-6 and diff<1.e-8
    return dict(grad=delta,explicit=diff)
if __name__=='__main__':
    checks={tag:check(tag) for tag in ['crystal64_30','crystal54_90','bare74_30','bare114_30','bf64_30']}
    print(checks);dump('verify',checks)
