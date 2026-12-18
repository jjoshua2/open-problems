from checknode import *
from transport import interpolate
import importlib.util
spec=importlib.util.spec_from_file_location("moving","nodes/state.py")
portable=importlib.util.module_from_spec(spec);spec.loader.exec_module(portable)
def run(item,verify=False):
    g=Gas(*map(int,item.split('_')))
    v=interpolate(g.r) if g.r in (40,70,80) else weights(item)
    path=dest.parent/f'params-{item}.npz'
    if not verify:np.savez(path,base=g.p,field=getj(g),node=v)
    p=dict(np.load(path))
    for k,a in [('base',g.p),('field',getj(g)),('node',v)]:np.testing.assert_array_equal(p[k],a)
    f=portable.make(dict(model=f'HEG{g.d}D',lattice='sc' if g.d==3 else 'square',params=dict(N_up=g.u,N_dn=g.u,rs=g.r)))
    x=samples(g)[:24,0].copy()
    x[1]=x[0]+np.tile([.39,-.94,.118][:g.d],g.n)
    x[2]=x[0];x[2,1]+=g.L
    x[3]=x[0];x[3,:2*g.d]=x[0,np.roll(np.arange(2*g.d),g.d)]
    val=np.array([f(p,t*g.r) for t in x])
    a=actual(g,x,v)
    y=ref(g,x)
    assert np.all(val[:,0]==y[:,2]*a[:,5]) and val[3,0]==-val[0,0]
    err=dict(log=max(abs(val[:,1]-a[:,2])),native=max(abs(val[:,1]-Model(g,v)(x))),symmetry=np.ptp(val[:4,1]))
    p0=dict(p,node=zero)
    err['original']=max(abs(np.array([f(p0,t*g.r)[1] for t in x])-y[:,1]))
    # Independent finite differences of the complete portable log amplitude.
    h=.00008 if g.d==3 else .0003
    def log(t):return f(p,g.r*t)[1]
    def test(t,row,pot):
        def L(q):return np.array([log(t+q*e) for e in np.eye(len(t))])
        l,r,u,w=L(-h),L(h),L(-2*h),L(2*h)
        grad=(8*(r-l)-w+u)/(12*h)
        lap=(16*(l+r)-u-w-30*log(t)).sum()/(12*h*h)
        E=1e6/g.n/g.r*pot-5e5/g.n/g.r**2*(lap+grad@grad)
        return [max(abs(grad-row[6:])),abs(E-row[0])]
    err['grad'],err['energy']=np.max([test(x[j],a[j],y[j,3]) for j in (0,4,5)],axis=0)
    print(item,err,flush=True)
    assert max(err[k] for k in err if k!='energy')<1e-6 and err['energy']<.02
    digest=sha256(path.read_bytes()).hexdigest()
    if not verify:store('export'+item,dict(sha256=digest,err=err))
    else:assert digest==json.load(open(dest/f'export{item}.json'))['sha256']
if __name__=='__main__':
    for k in sys.argv[1:]:
        if k!='--verify':run(k,'--verify' in sys.argv)
