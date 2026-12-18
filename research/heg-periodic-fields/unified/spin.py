"""Export standalone projected models and check them against two native paths."""
import state as portable
from projection import *
from hashlib import sha256
comb=ct.CDLL('./unified/power.so').combined
comb.argtypes=[I,R,P,P,P];comb.restype=None
def calc(g,x,v):
    x=np.ascontiguousarray(x).reshape(-1,42)
    a=np.zeros((len(x),44))
    comb(len(x),2*np.pi/g.L,x.ctypes.data,v.ctypes.data,a.ctypes.data)
    return a
def spinfn(g,v):
    return Fast(g,np.r_[np.zeros(41),v[:44],0.,0.,v[-1]],8,v[44:56].copy())
def spinvec(r):
    z=np.array(json.load(open(dest/f'project{r}.json'))['spin'])
    assert not np.any(z[44:46])
    return np.r_[z[:44],z[46:]]
def export(r):
    g=Gas(14,r);v=spinvec(r)
    path=dest.parent/f'params-rs{r}.npz'
    np.savez(path,base=g.p,field=v)
    p=dict(np.load(path))
    assert p['base'].shape==(36,) and p['field'].shape==(57,)
    f=portable.make(dict(model='HEG3D',lattice='sc',params=dict(rs=r,N_up=7,N_dn=7)))
    fn=spinfn(g,v)
    x=np.load(cache/f'ux{r}.npy',mmap_mode='r')[:,0].copy()
    x[1]=x[0]+np.tile([.39,-.94,.118],14)
    x[2]=x[0];x[2,1]+=g.L
    x[3]=x[0];x[3,:6]=x[0,[3,4,5,0,1,2]]
    val=np.array([f(p,t*r) for t in x])
    base=g.draw(x=x)
    z=calc(g,x,v)
    assert np.all(val[:,0]==base[:,1]) and val[0,0]==-val[3,0]
    err=dict(log=max(abs(val[:,1]-fn(x))),other=max(abs(val[:,1]-base[:,0]-z[:,0])),symmetry=np.ptp(val[:4,1]))
    d=.0002
    def deriv(fun):return (8*(fun(d)-fun(-d))-fun(2*d)+fun(-2*d))/(12*d)
    u=np.random.default_rng(23).normal(size=42);u/=np.linalg.norm(u)
    err['direction']=max(abs(deriv(lambda h:f(p,r*(t+h*u))[1])-u@(base[j,6:]+z[j,2:])) for j,t in enumerate(x[:8]))
    err['lap']=max(abs(deriv(lambda h:np.trace(calc(g,t+h*np.eye(42),v)[:,2:]))-z[j,1]) for j,t in enumerate(x[:8]))
    assert max(err.values())<1e-6,err
    Y=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,42))
    B=2*(fn(.85*Y)-fn(Y))+42*np.log(.85)
    a=dict(sha256=sha256(path.read_bytes()).hexdigest(),errors=err,uniform_positive=int((B>0).sum()),maxB=B.max())
    record(f'export{r}',a)
    print(r,a,flush=True)
if __name__=='__main__':
    for r in sys.argv[1:]:export(int(r))
