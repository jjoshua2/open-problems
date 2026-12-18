from modefit import *
import importlib.util
sp=importlib.util.spec_from_file_location('tested','modes/state.py')
tested=importlib.util.module_from_spec(sp)
sp.loader.exec_module(tested)
def instance(g):
    return dict(model=f'HEG{g.d}D',lattice='sc' if g.d==3 else 'square',params=dict(N_up=g.u,N_dn=g.u,rs=g.r))
def details(g,x,c,v):
    a=amplitude(g,x,c)
    z=dets(g,x,v,dress)[:,0]
    K=5e5/g.n/g.r**2
    G=a[:,6:]+z[:,3:]
    V=a[:,4]*1e6/g.n/g.r
    l=a[:,2]+z[:,2]
    e=V-K*(l+(G*G).sum(1))
    return e,V+K*(G*G).sum(1),z[:,1],a[:,0]+z[:,0],G,l
class New(Model):
    def __init__(self,g,v,c):
        super().__init__(g,v[:17],field=c)
        self.v=np.ascontiguousarray(v,dtype=float)
        assert self.v.shape==(23,)
        self.sim=dress.simulate
        self.args=(*self.args[:-1],self.v.ctypes.data)
def test(item):
    import jax
    jax.config.update('jax_enable_x64',True)
    import jax.numpy as jnp
    g,v,c=source(item)
    v=np.r_[v,.001,.004,-.002,.004,.003,.005]
    p=dict(base=g.p,node=v,field=c)
    x=old(item,64)[2][:12,0].copy()
    a=x[0].reshape(g.n,g.d)
    x[1]=x[0];x[1,2]+=g.L
    x[2]=(a+.415).flatten()
    x[3]=-x[0]
    x[4]=np.roll(a,g.u,axis=0).flatten()
    x[5]=a[:,::-1].flatten()
    x[6]=a[np.r_[1,0,2:g.n]].flatten()
    e,kin,sg,l,G,lap=details(g,x,c,v)
    f=tested.make(instance(g),jnp)
    def value(p,t):return f(p,g.r*t)[1]
    @jax.jit
    def run(p,t):
        sign,mag=f(p,g.r*t)
        grad=jax.grad(value,1)
        return sign,mag,grad(p,t),jnp.trace(jax.jacfwd(grad,1)(p,t))
    y=[run(p,t) for t in x]
    z,b,d,t=map(np.asarray,zip(*y))
    a=New(g,v,c)(x)
    assert np.all(z==sg) and np.all(z[:6]==z[0]) and z[6]==-z[0]
    err=dict(log=max(abs(l-b)),proposal=max(abs(a-b)),symmetry=np.ptp(b[:7]),gradient=abs(G-d).max(),lap=max(abs(lap-t)))
    print(item,err,flush=True)
    assert max(err.values())<1e-6
    save('jax'+item,dict(version=jax.__version__,coeff=v.tolist(),err=err))
if __name__=='__main__':
    for i in sys.argv[1:]:test(i)
