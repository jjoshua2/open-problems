"""Translation projection with a signed mixture bridge. t=0, +/-1 select sampled translation
within each three-point set. Common displacements preserve all radial features and pair forces."""
from transport import *
def project(key,rep=2):
    y=bank('race'+key);n=(y.shape[-1]-7)//2;N=y.shape[0]*y.shape[1];record=load(key)
    p=np.array(record['p'] if n==128 else record['history'][-1]['p']);site=np.ascontiguousarray(record['site'])
    lib=ct.CDLL('./competition/'+('large' if n==128 else 'tri')+'.so')
    lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
    def ev(x):
        x=np.ascontiguousarray(x.reshape(-1,2*n));z=np.empty((len(x),2*n+3))
        lib.fermion(2,n,32.,p.ctypes.data,site.ctypes.data,0,len(x),0,0,0,.1,x.ctypes.data,z.ctypes.data,None)
        assert np.isfinite(z).all()
        return z
    x=y[:,:,7:].reshape(N,n,2);L=fc.a.copy()
    if key.startswith('stripe'):L[0]*=2
    a=ev(x[:3])
    for u in L:
        b=ev(x[:3]+u)
        assert abs(a[:,0]-b[:,0]).max()<1.e-7 and np.all(a[:,2]==b[:,2])
    seed=217000000+n+{'stripe32':100,'WCfm32':200,'LWCfm0':300,'LWCfm1':400}[key]
    rng=np.random.default_rng(seed);sig=np.sqrt(2/(p[0]*n))
    z=rng.normal(size=(rep*N,2))*sig@np.linalg.inv(L);z-=np.rint(z)
    mask=rng.random(rep*N)<.03;z[mask]=rng.random((mask.sum(),2))-.5
    u=z@L;density=np.zeros(rep*N)
    for d in product(range(-2,3),repeat=2):
        density+=np.exp(-np.sum((u+np.array(d)@L)**2,axis=-1)/(2*sig*sig))
    density=.97*density+.03*(2*np.pi*sig**2)/np.linalg.det(L)
    j=rng.choice([-1,0,1],rep*N,p=[.04,.92,.04])
    def all3(t):
        d=((t-j[:,None])*u/2).reshape(rep,N,1,2)
        return ev(x+d)
    l,m,r=map(all3,[-1,0,1])
    den=np.logaddexp(np.log(.92)+2*m[:,0],np.log(.04)+np.logaddexp(2*l[:,0],2*r[:,0]))
    W=l[:,2]*r[:,2]*np.exp(l[:,0]+r[:,0]-den)/density
    def lap(z):return z[:,1]+np.sum(z[:,3:]**2,axis=1)
    sam=np.stack([l,m,r])[j+1,np.arange(rep*N)]
    def avg(x):return x.reshape(rep,*y.shape[:2]).mean(0)
    assert abs(avg(sam[:,0])-y[:,:,0]).max()<1.e-7
    assert abs(-avg(lap(sam))*5e5/n/32**2-y[:,:,2]).max()<1.e-5
    cm=avg(np.sum(sam[:,3:].reshape(rep*N,n,2).sum(1)**2,1))*5e5/n**2/32**2
    cell=np.ascontiguousarray(fc.L if n==128 else 8*fc.a);xs=np.ascontiguousarray(x)
    F=np.empty((*y.shape[:2],3,2*n+1))
    slope(n,N,int(p[99]),cell.ctypes.data,p.ctypes.data,xs.ctypes.data,F.ctypes.data)
    ret=dict(seed=seed,rep=rep,negative=(W<0).mean(),Wmax=abs(W).max()/W.mean(),predicted=5e5*p[0]/(n*32**2),cm=err(leave(cm)),rows={})
    a=avg(W);b=avg(-.5*W*(lap(l)+lap(r)))
    for rs in [30,31,32,33]:
        t=np.r_[rs-32,[np.sqrt(rs/32)-1]*2];K=5e5/n/rs**2
        u=t@F;w=np.exp(2*(u[:,:,0]-u[:,:,0].mean()))
        # IBP against the translated cross product permits the same positive envelope at both ends.
        V=32/rs*y[:,:,4]+K*np.sum(u[:,:,1:]**2,2)
        E=leave(w*(a*V+K*b))/leave(w*a)
        e0=leave(w*(V+(32/rs)**2*y[:,:,2]))/leave(w)
        assert abs(e0[0]-load('trend'+key)['rows'][str(rs)]['E'][0])<1.e-6
        ret['rows'][rs]=dict(E=err(E),gain=err(e0-E),ess=(w*a).mean()**2/((w*a)**2).mean(),norm=err(leave(w*a)))
    print(key,ret,flush=True);save('move'+key,ret)
if __name__=='__main__':
    for key in sys.argv[1:]:project(key)
