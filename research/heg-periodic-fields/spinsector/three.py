"""108 = det U. Both translations preserve all three colors and stripe parity."""
from stripe import *
from types import SimpleNamespace
import generate,forecast128 as fc
U=np.array([[12,-6],[6,6]]);L=U@fc.a;B=2*np.pi*np.linalg.inv(L.T)
f=fc.sp.grid@np.linalg.inv(U);ix=fc.sp.grid[np.all((f>=-1e-9)&(f<1-1e-9),1)]
X=np.ascontiguousarray(ix@fc.a);colors=(ix[:,0]-ix[:,1])%3
assert len(X)==108 and np.all((U[:,0]-U[:,1])%3==0) and np.array_equal(np.bincount(colors),[36]*3)
def source():
    env=dict(vars(lc),fc=SimpleNamespace(L=L))
    code=inspect.getsource(lc.build).split('    tri.subprocess.run(')[0]+'    return s'
    exec(code.replace('18.8','16.9'),env);s=env['build']()
    s=s.replace('n==128','n==108').replace('cell(128,b)','cell(108,b)').replace('energy(x)/128','energy(x)/108')
    s=s.replace('l<256','l<216').replace('sq(9.4)','sq(8.45)').replace('*257','*217')
    assert np.min(1/np.linalg.norm(np.linalg.inv(L),axis=0))>16.9
    return s
def build():
    s=source()
    generate.compile_cpp(s,'hexgeom')
def make(tag):
    isPW=tag in ['PM','FM']
    old=('stripe' if tag in ['spiral','stripe'] else tag)
    p=np.r_[load(old+'32')['history'][-1]['p'],0.]
    p[[39,72,98,99]]*=108/64
    u=int(p[99]);site=X
    if isPW:
        q=(fc.sp.grid+[.5,0])@B
        q=q[(q[:,0]>1e-8)|((abs(q[:,0])<1e-8)&(q[:,1]>0))]
        q=q[np.argsort(np.round((q*q).sum(1),10),kind='stable')]
        site=np.ascontiguousarray(np.tile(q[:u//2],(108//u,1)))
    elif tag=='stripe':
        site=np.ascontiguousarray(X[np.argsort(ix[:,0]%2,kind='stable')])
    elif tag=='spiral':
        site=np.ascontiguousarray(np.r_[X.ravel(),colors])
    return p,site
class Trial108:
    def __init__(self,tag,p=None):
        self.tag=tag;self.spin=tag=='spiral'
        self.p,self.site=make(tag)
        if p is not None:self.p=p
        self.lib=ct.CDLL('./spinsector/'+('helix' if self.spin else 'hexgeom')+'.so')
        self.lib.fermion.argtypes=fn.argtypes;self.lib.fermion.restype=None
        self.lib.testpot.argtypes=[V,D];self.lib.testpot.restype=D
    def ev(self,x,spec=None):
        x=np.ascontiguousarray(x.reshape(-1,216));seed,ch,count,burn,thin=spec or [0,0,0,0,0]
        y=np.empty((len(x),count,223) if seed else (len(x),221 if self.spin else 219))
        self.lib.fermion(2,108,32.,self.p.ctypes.data,self.site.ctypes.data,seed,len(x),burn,count,thin,.154,x.ctypes.data,y.ctypes.data,None)
        assert np.isfinite(y).all()
        return y
    def initial(self,seed,ch):
        rng=np.random.default_rng(seed);x=np.empty((ch,108,2))
        for i in range(ch):
            if self.tag in ['FM','PM'] and i%2:x[i]=rng.random((108,2))@L;continue
            if self.tag=='stripe':z=self.site
            else:z=rng.permutation(X)
            x[i]=z+rng.normal(size=X.shape)*(.3 if i%2 else .41)
        return x
    def check(self):
        mad=[self.lib.testpot(X.ctypes.data,b) for b in [3.95,4.25,4.65]]
        assert max(abs(np.array(mad)+1.1061025867))<1.e-8,mad
        x=self.initial(74,2)[0];v=self.ev(x)[0]
        for b,r in enumerate(L):
            y=x.copy();y[0]+=r;z=self.ev(y)[0]
            ph=np.cos(z[2]-v[2]) if self.spin else z[2]*v[2]
            assert abs(ph-(-1)**(b==0))<1.e-7 and abs(z[0]-v[0])<1.e-6
        def fd(h):
            a,b=np.split(self.ev(np.r_[x.ravel()+h*np.eye(216),x.ravel()-h*np.eye(216)]),2)
            return np.r_[np.trace(a[:,3:219]-b[:,3:219]),a[:,0]-b[:,0]]/(2*h)
        d=(4*fd(.000025)-fd(.00005))/3
        err=abs(d-np.r_[v[1]+(v[220] if self.spin else 0.),v[3:219]])
        assert err.max()<.002,err.max()
        return dict(mad=mad,fd=err.max())
def sample(tag,j=0,p=None,params=None,label=None):
    m=Trial108(tag,p);idx=['FM','WCfm','stripe','PM','spiral'].index(tag)
    key='hex'+(label or tag)+str(j);spec=[245000000+10000*idx+100*j,* (params or (12,352,2200,6))]
    check=m.check();print(key,check,flush=True)
    t=time.time();y=m.ev(m.initial(*spec[:2]),spec);stats=desc(y)
    print(key,stats,time.time()-t,flush=True)
    save(key,dict(p=m.p,check=check,spec=spec,stats=stats,tag=tag))
    np.save(cache/key,y)
if __name__=='__main__':
    if len(sys.argv)==1:build()
    for tag in sys.argv[1:]:sample(tag)
