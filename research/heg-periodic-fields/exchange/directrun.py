from measure import *
import solve
from bf2 import init
def compact(tag,scale=1.,order=1):
    spec=read('screen'+tag);u=np.array(spec['dipole']['step'])
    return np.r_[u[:10],u[20:30],-u@spec['center'],scale,order]
def system(tag,coeff):
    y,d,n,tri,r=info(tag)
    if tag.startswith('crystal') or tri:
        s,p=get_model(d,r,'crystal')
        if tri and not tag.startswith('crystal'):
            s=System(2,r,'fluid');init(s)
            if r<30:p=np.array(json.load(open(dest/(f'lowerfluid64_{r}.json')))[-1]['params'])
            else:
                z=json.load(open(dest/(tag+'.json')))
                p=np.array((z['steps'][-1] if 'steps' in z else z)['params'])
            file='twist'
        else:file='sites'
        p=np.r_[p,coeff]
        obj=ct.CDLL('./exchange/'+file+'.so')
        solve.fn=obj.fermion;solve.fn.argtypes=fn.argtypes;solve.fn.restype=None
        s.size=len(p)
        def ev(x):return s.evaluate(p,x)[0]
        def sample(seed,h,burn,thin):return s.draw(p,seed,h[0],burn,h[1],thin)
    else:
        s=None
        if tag.startswith('bare'):p=np.array(json.load(open('stiffness/data/'+tag+'.json'))['params'])
        elif tag.startswith('follow'):p=np.array(json.load(open(dest/f'fluid{r}.json'))[-1]['params'])
        else:raise ValueError(tag)
        p=np.r_[p,coeff]
        obj=ct.CDLL('./exchange/'+('cube' if d==3 else 'square')+'.so')
        obj.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];obj.sample.restype=None
        def ev(x):
            x=np.ascontiguousarray(x.reshape(-1,n*d))
            y=np.empty((len(x),n*d+6))
            obj.sample(d,n,n//2,r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,y.ctypes.data,None,None)
            return y[:,np.r_[0,2,1,6:6+n*d]]
        def sample(seed,h,burn,thin):
            step=(.18*(30/r)**.24*(14/n)**.10 if d==3 else .21*(30/r)**.25*(14/n)**.15)
            z=np.empty((*h,7+n*d))
            obj.sample(d,n,n//2,r,p.ctypes.data,seed,h[0],burn,h[1],thin,step,None,z.ctypes.data,None,None)
            z[:,:,2:4]*=np.array([-1,1])*5e5/n/r**2
            z[:,:,2]-=z[:,:,3]
            return z
    return s,p,ev,sample
def verify(tag,coeff):
    y,d,n,t,r=info(tag);x=y[0,:20,7:].copy()
    s,p,ev,sample=system(tag,np.r_[np.zeros(21),1.,1.])
    a=ev(x);np.testing.assert_allclose(a[:,0],y[0,:len(a),0],atol=1e-7,rtol=0)
    s,p,ev,sample=system(tag,coeff)
    b=ev(x);z=calc(x,d,n,t)[:,np.r_[0:10,20:30]]
    w=coeff[:20]@z;sc=coeff[-2];v=(w[:,0]+coeff[20])/sc;u=v/np.hypot(1,v)
    log=np.arcsinh(v);q=np.ones_like(u)
    if coeff[-1]>=1:log+=u**3/6;q+=.5*u*u/(1+v*v)
    if coeff[-1]>=2:log+=7./40*u**5;q+=.875*u**4/(1+v*v)
    diff=max(abs(b[:,0]-a[:,0]-sc*log));grad=np.max(abs(b[:,3:]-a[:,3:]-w[:,1:]*(q/np.hypot(1,v))[:,None]))
    def fd(h):
        x0=x[1];X=np.r_[x0+np.eye(d*n)*h,x0-np.eye(d*n)*h]
        g=ev(X)[:,3:]
        return np.trace(g[:d*n]-g[d*n:])/(2*h)
    lap=(4*fd(.0001)-fd(.0002))/3-b[1,1]
    error=abs(lap)*5e5/(n*r*r)
    print(tag,'checks',diff,grad,lap,error,flush=True)
    assert max(diff,grad)<1.e-7 and error<.003
    return dict(log=diff,grad=grad,lap=lap,energy=error)
def run(tag,coeff,key,seed,h=(16,768),burn=2400,thin=6):
    y,d,n,t,r=info(tag)
    test=verify(tag,coeff)
    s,p,ev,sample=system(tag,coeff)
    Y=sample(seed,h,burn,thin)
    assert np.isfinite(Y).all()
    E=desc(Y)
    b=stat(y[:,:,5]);u=E['E']
    gain=[b[0]-u[0],np.hypot(b[1],u[1])]
    a=dict(tag=tag,seed=seed,shape=h,burn=burn,thin=thin,patch=coeff.tolist(),verify=test,stats=E,baseline=b,gain=gain)
    if s is not None:
        a['peaks']=s.peaks(Y)
        if s.kind=='crystal':a['projection']=proj(s,p,Y,seed+50)
    print(key,'gain',np.round(gain,3),'E',np.round(u,3),'group/time',np.round([E['groups'],E['time']],2),'balance',np.round(E['balance'],2),'acc',round(E['acceptance'],2),flush=True)
    np.save(cache/key,Y);dump(key,a)
if __name__=='__main__':
    for i,tag in enumerate(sys.argv[1:]):run(tag,compact(tag),'dip'+tag,77000000+i*100)
