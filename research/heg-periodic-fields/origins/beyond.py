"""Evaluate both transfer prescriptions with fresh direct sampling at each endpoint."""
from stationary import *
def prediction(r,side):
    return -.15*(r-20) if side=='L' else 6*(np.sqrt(20/r)-1)
def params(n,r,t):
    b=base(n,r);v=t*np.delete(pt.W,1)/float(r)**np.r_[3,5:12]
    b[:8]+=v;b[8:16]-=v
    return b
def run(n,r,side):
    t=prediction(r,side);alt=prediction(r,'B' if side=='L' else 'L')
    b=params(n,r,t)
    h=(20,896);y=np.empty((*h,7+2*n));step=.21*(30/r)**.25*(14/n)**.15
    seed=18500000+n*1000+r+(side=='L')*100000
    targets.native.sample(2,n,n//2,r,b.ctypes.data,seed,h[0],3200,h[1],6,step,None,y.ctypes.data,None,None)
    x=np.ascontiguousarray(y[:,:,7:].reshape(-1,2*n))
    a=np.empty((len(x),1+2*n))
    lib.basis(n,len(x),pt.C,x.ctypes.data,pt.W.ctypes.data,a.ctypes.data)
    F=a[:,0].reshape(h);Q=(5.e5/n/r**2*np.sum(a[:,1:]**2,1)).reshape(h);E=y[:,:,5]
    d=estimate(E,F,Q,r=20)
    u=d.get('root',d['newton'])
    v=dict(t=t,seed=seed,h=h,r=r,n=n,energy=descr(E),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean(),
        optimum=[u[0]+t,u[1]],atParent=tilted(E,F-F.mean(),Q,np.zeros(h),-t),
        atOther=tilted(E,F-F.mean(),Q,np.zeros(h),alt-t),local=d)
    del d['linear'],d['bounded']
    print(n,r,side,'opt',np.round(v['optimum'],3),'direct',np.round(v['energy']['energy'],2),'ESS',round(v['atOther']['ess'],3),flush=True)
    np.save(cache/('ext%s%d_%d'%(side,n,r)),y)
    return v
if __name__=='__main__':
    for item in sys.argv[1:]:
        n,r=map(int,item.split('_'));a,b=[run(n,r,s) for s in 'LB']
        E,P=a['energy']['energy'],b['energy']['energy']
        (dest/('far'+item+'.json')).write_text(json.dumps(dict(linear=a,bounded=b,gainLinear=[P[0]-E[0],np.hypot(P[1],E[1])]),indent=1))
