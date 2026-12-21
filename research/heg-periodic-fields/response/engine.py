"""Common native solver for square, triangular, cubic, and pinned states."""
from features import *
import solve, directrun as dr
from bf2 import init
from interpolate import model as original
class Trial:
    def __init__(self,tag,r,mode="full"):
        self.tag=tag;self.r=r;self.y=y=bank(tag)
        self.d,self.n,tri=geom(y);self.crystal='crystal' in tag
        self.K=5e5/self.n/r**2;self.s=None
        self.key=key='sites' if self.crystal else 'twist' if tri else 'cube' if self.d==3 else 'square'
        self.lib=lib=ct.CDLL('./response/'+key+'.so')
        if tag.startswith(('interp','audit','focus','hold')):
            self.s,p=original(r,self.crystal)
        else:
            rec=read(tag)
            self.s,p,_,_=dr.system(rec['tag'],np.array(rec['patch']))
        if self.s is not None:
            lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
            self.s.size=len(p)+31
        else:
            lib.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];lib.sample.restype=None
        self.base=len(p)
        self.parent=np.r_[p,np.zeros(31)]
        if mode:
            z=result('screen'+tag)[mode]
            self.p=np.r_[p,z['params'],z['offset']]
        else:self.p=self.parent.copy()
        if key=='twist':
            self.p=np.r_[self.p,self.s.site[-16:]]
            self.parent=np.r_[self.parent,self.s.site[-16:]]
    def activate(self,p):
        if self.s is not None:
            solve.fn=self.lib.fermion
            if self.key=='twist':self.s.site[-16:]=p[-16:]
        return np.ascontiguousarray(p[:self.base+31])
    def ev(self,p,x):
        p=self.activate(p)
        x=np.ascontiguousarray(x.reshape(-1,self.d*self.n),float)
        if self.s is not None:return self.s.evaluate(p,x)[0]
        y=np.empty((len(x),self.d*self.n+6))
        self.lib.sample(self.d,self.n,self.n//2,self.r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,y.ctypes.data,None,None)
        return y[:,np.r_[0,2,1,6:y.shape[1]]]
    def draw(self,p,seed,chains=16,saves=640,burn=2400,thin=6):
        p=self.activate(p);d,n,r=self.d,self.n,self.r
        if self.s is not None:y=self.s.draw(p,seed,chains,burn,saves,thin)
        else:
            step=(.18*(30/r)**.24*(14/n)**.10 if d==3 else .21*(30/r)**.25*(14/n)**.15)
            y=np.empty((chains,saves,7+n*d))
            self.lib.sample(d,n,n//2,r,p.ctypes.data,seed,chains,burn,saves,thin,step,None,y.ctypes.data,None,None)
            y[:,:,2:4]*=np.array([-1,1])*self.K
            y[:,:,2]-=y[:,:,3]
        assert np.isfinite(y).all()
        return y
    def evalenergy(self,p,y):
        v=self.ev(p,y[:,:,7:])
        h=y.shape[:2]
        e=y[:,:,4] if self.s else y[:,:,4]*1e6/self.n/self.r
        E=e-self.K*(v[:,1]+(v[:,3:]**2).sum(1)).reshape(h)
        return (v[:,0].reshape(h),v[:,2].reshape(h),E)
    def verify(self):
        y=self.y[:2,:10];x=y[:,:,7:];p=self.p
        a=self.ev(self.parent,x);b=self.ev(p,x)
        np.testing.assert_allclose(a[:,0],y[:,:,0].ravel(),atol=2.e-7,rtol=0)
        np.testing.assert_allclose(self.evalenergy(self.parent,y)[2],y[:,:,5],atol=1.e-5,rtol=0)
        z=calc(x,self.d,self.n,self.n==64)[:,np.r_[:10,20:40]]
        co=p[self.base:self.base+31]
        w=co[:30]@z;u,q=gate(w[:,0]+co[30])
        log=max(abs(b[:,0]-a[:,0]-u));g=np.max(abs(b[:,3:]-a[:,3:]-q[:,None]*w[:,1:]))
        def trace(h):
            dx=h*np.eye(self.n*self.d)
            t=x[0,1]
            v=self.ev(p,np.r_[t+dx,t-dx])[:,3:]
            l,r=np.split(v,2);return np.trace(l-r)/(2*h)
        e=abs((4*trace(.0001)-trace(.0002))/3-b[1,1])*self.K
        assert log<1e-7 and g<1e-7 and e<.003,(log,g,e)
        return dict(log=log,grad=g,energy=e)
    def details(self,p,y,seed):
        rec=dict(stats=desc(y),shape=list(y.shape[:2]),seed=seed,params=p.tolist())
        if self.s:
            rec['peaks']=self.s.peaks(y)
            if self.crystal:rec['projection']=proj(self.s,self.activate(p),y,seed+47)
        return rec
def direct(tag,r,seed):
    m=Trial(tag,r);v=m.verify();print('checked',tag,v,flush=True)
    y=m.draw(m.p,seed)
    z=m.details(m.p,y,seed);z['verify']=v
    np.save(cache/('q'+tag),y);dump('q'+tag,z)
    print(tag,z['stats']['E'],np.round([z['stats']['groups'],z['stats']['time'],*z['stats']['balance']],2),flush=True)
if __name__=='__main__':
    for i,item in enumerate(sys.argv[1:]):
        tag,r=item.split(':');direct(tag,int(r),91000000+1000*i)
