from measure import *
def once(tag):
    rec=read(tag);p=np.array(rec['patch'])
    y,d,n,t,r=info(rec['tag'])
    a=np.load(cache/(tag+'.npy'),mmap_mode='r')
    x=a[:,:,7:].reshape(-1,n*d)
    u=p[:20]
    def proj0(z):
        w=calc(z,d,n,t)[:,np.r_[0:10,20:30]]
        return u@w
    S=np.vstack([proj0(x[i:i+192]) for i in range(0,len(x),192)])
    e=a[:,:,5].copy();K=(5e5/n/r**2*np.sum(S[:,1:]**2,1)).reshape(e.shape)
    Z=S[:,0].reshape(e.shape)+p[20]
    def gate(lam,s,m):
        x=lam*Z/s;y=x/np.hypot(1,x)
        v=np.arcsinh(x);q=np.ones_like(x)
        if m>=1:v+=y**3/6;q+=.5*y*y/(1+x*x)
        if m>=2:v+=.175*y**5;q+=.875*y**4/(1+x*x)
        return v*s,q*lam/np.hypot(1,x)
    v0,q0=gate(1,*p[-2:])
    def score(h,lam,s,m):
        v,q=gate(lam,s,m)
        w=np.exp(2*(v-v0))[h];z=(e+K*(q-q0)**2)[h]
        return dict(gain=err(leave(e[h])-leave(z*w)/leave(w)),ess=w.mean()**2/np.mean(w*w),peak=w.max()/w.mean())
    i=len(a)//2
    table=[([l,s,m],score(slice(i),l,s,m)) for s,m in [(1,1),(1,2),(1.5,2),(2,2),(3,2)] for l in [.8,1,1.2,1.4]]
    best=max([(z,q) for z,q in table if q['ess']>.52],key=lambda y:y[1]['gain'][0])
    b=score(slice(i,None),*best[0]);fixed=score(slice(None),1,2,2)
    print(tag,best[0],np.round(b['gain'],3),round(b['ess'],3),'fixed',np.round(fixed['gain'],3),round(fixed['ess'],3),flush=True)
    dump('scale'+tag,dict(best=best,check=b,fixed=fixed,table=table))
if __name__=='__main__':
    for t in sys.argv[1:]:once(t)
