"""Lattice-periodic linear combination of Gaussian orbitals with the opposite sublattice."""
from translate import *
import solve
hop=ct.CDLL('./lattice/neighbors.so')
hop.fermion.argtypes=fn.argtypes;hop.fermion.restype=None
solve.fn=hop.fermion
def mix(s,l):
    m=s.n//2;p=s.x[:m];q=s.x[m:]
    a=np.zeros((m,m))
    ann=np.linalg.norm(s.L[0])/s.m*(np.sqrt(3)/2 if s.d==3 else 1.)
    for t in product(range(-1,2),repeat=s.d):
        b=np.linalg.norm(p[:,None]-q+np.array(t)@s.L,axis=2)
        a+=np.isclose(b,ann)*(-1. if s.d==2 and t[0]%2 else 1.)
    assert np.all(abs(a).sum(0)==(8 if s.d==3 else 4))
    # Rows correspond to input localized orbitals (up first), columns to output opposite-spin orbitals.
    s.site=np.r_[s.x.ravel(),l*a.ravel(),l*a.T.ravel()]
def scan(s):
    y=np.load(cache/(s.tag+'.npy'));p=get(s)
    h=y.shape[:2];x=y[:,:,7:].reshape(-1,s.h)
    K=5e5/(s.n*s.r**2)
    def point(l,z):
        mix(s,l);a=s.evaluate(p,x[z])[0];e=y[:,:,4].ravel()[z]-K*(a[:,1]+(a[:,3:]**2).sum(1))
        t=y[:,:,1].ravel()[z]*a[:,2]*np.exp(a[:,0]-y[:,:,0].ravel()[z])
        return t,e
    w,e=point(0.,slice(0,10));assert max(abs(w-1))<1.e-7 and max(abs(e-y[:,:,5].ravel()[:10]))<1.e-6
    # Central tangent of the signed state, estimated with half the chains.
    z=slice(0,len(x)//2,3);step=1e-4
    wp,ep=point(step,z);wm,em=point(-step,z);t=(wp-wm)/(2*step);e=y[:,:,5].ravel()[z];u=e.mean()
    hu=(wp*(ep-u)-wm*(em-u))/(2*step)-t.mean()*(e-u);t-=t.mean()
    g=t@(e-u)/len(t);H=t@hu/len(t)
    l=np.clip(-g/max(1e-3,H),-.08,.08);l=np.clip(l,-.30/t.std(),.30/t.std())
    ans=dict(g=g,H=H,step=l,sigma=l*t.std(),pred=-2*g*l-H*l*l)
    for key,val in [('test',l),('opposite',-l)]:
        z=slice(len(x)//2,None);t,e=point(val,z);W=t*t
        def v(a):return leave(a.reshape(h[0]//2,h[1]))
        gain=leave(y[h[0]//2:,:,5])-v(e*W)/v(W)
        ans[key]=dict(gain=err(gain),ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean(),sign=np.mean(t<0))
    print(s.tag,ans,flush=True)
    (dest/('hop'+s.tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:
        d,r=map(int,item.split('_'));scan(System(d,r))
