"""Fresh forward and reverse checks at parameters frozen before new walks."""
from tangent import *
from sweep import descr,rh
from analyze import split_z
def step(r):return -.15*(r-20)
def run(item):
    n,r=map(int,item.split('_'));t=step(r);a=base(n,r);b=adjust(a,r,t);c,w=direction(n)
    ans={}
    for side,sign in [('reverse',-1),('forward',1)]:
        par=b if sign<0 else a
        seed=15000000+100*n+r+(50000 if sign>0 else 0)
        h=(16,896);prop=.21*(30/r)**.25*(14/n)**.15
        y=np.empty((*h,7+2*n))
        targets.native.sample(2,n,n//2,r,par.ctypes.data,seed,h[0],3000,h[1],6,prop,None,y.ctypes.data,None,None)
        x=np.ascontiguousarray(y[:,:,7:].reshape(-1,n*2))
        u=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,u.ctypes.data)
        E=y[:,:,5];cost=(u[:,1:]**2).sum(1).reshape(h)*(5.e5/n/r**2*t**2)
        L=2*sign*t*u[:,0].reshape(h);W=np.exp(L-L.max())
        def av(v):return leave(v.mean(1))
        def check(E,other):
            return sign*(av(E)-av(W*other)/av(W))
        v=check(E,E+cost)
        pert=E+cost
        u0=sign*((E-E.mean())-W*(pert-np.sum(W*pert)/W.sum())/W.mean())
        y0=np.empty((len(x),454));p=kernel(n)
        native.measure(n,len(x),x.ctypes.data,p.ctypes.data,y0.ctypes.data)
        D=(y0[:,2::2]@model(n)[1]).reshape(h)
        entry=dict(seed=seed,chains=h,accept=y[:,-1,6].mean(),logrh=rh(y[:,:,0]),energy=descr(E),gain=jk(v),
           shift=jk(-check(D,D)),spin=jk(av(D)),checks=split_z(u0),ess=W.mean()**2/np.mean(W**2),peak=W.max()/W.mean())
        print(item,side,entry['gain'],entry['ess'],entry['logrh'],entry['checks'],flush=True)
        ans[side]=entry
    u=ans['forward']['energy']['energy'];v=ans['reverse']['energy']['energy']
    ans.update(t=t,original=a.tolist(),adjusted=b.tolist(),direct=[u[0]-v[0],np.hypot(u[1],v[1])])
    (out/('validate'+item+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
