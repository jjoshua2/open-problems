import square_state
from bands import *
from hashlib import sha256
def export2(item):
    g,c,o,s=init(item)
    v=np.asarray(json.load(open(dest/f'bands{item}.json'))['models']['high'])
    a=v[np.r_[3:8,11:17]]
    path=dest.parent/f'square74-rs{g.r}.npz'
    np.savez(path,base=g.p,coeff=c,band=a)
    p=dict(np.load(path))
    f=square_state.make(74,g.r)
    x=np.load(cache/f'wave{item}.npy')[:,0,7:].copy()
    x[1]=x[0]+np.tile([.3,.78],74)
    x[2]=x[0];x[2,3]+=g.L
    x[3]=x[0];x[3,:4]=x[0,[2,3,0,1]]
    z=draw(g,c,o,x=x)
    t=contract(fields2(g,x),v,1.5)
    y=np.array([f(p,w*g.r) for w in x])
    assert np.all(y[:,0]==z[:,1]) and y[3,0]==-y[0,0]
    err=max(abs(y[:,1]-z[:,0]-t[:,0]))
    u=np.random.default_rng(890).normal(size=148);u/=np.linalg.norm(u)
    d=.0002
    def fd(w):
        def h(l):return f(p,g.r*(w+l*u))[1]
        return (8*(h(d)-h(-d))-h(2*d)+h(-2*d))/(12*d)
    dg=max(abs(fd(w)-u@(z[j,6:]+t[j,1:])) for j,w in enumerate(x[:6]))
    ans=dict(log=err,direction=dg,symmetry=np.ptp(y[:4,1]),sha256=sha256(path.read_bytes()).hexdigest())
    print(item,ans)
    assert max(err,dg,ans['symmetry'])<1e-6
    record('export'+item,ans)
if __name__=='__main__':
    for item in ['74_10','74_20']:export2(item)
