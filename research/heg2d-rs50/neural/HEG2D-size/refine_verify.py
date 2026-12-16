# SPDX-License-Identifier: Apache-2.0
"""Test the independent complex-moment implementation and full transported state."""
import refine_test as rt
from refine_lock import *
import angular26, size_checks
def verify(name):
    archive=name in rt.dev.cases
    if archive:
        tag=rt.dev.cases[name]
        folder,k=mb.cases[tag]
        pth=Path(folder,k+'_model.npz') if name!='train' else Path('../HEG2D-tangent/models',k+'_close','params.npz')
    else:
        folder,k=root,cell(int(name))
        pth=state(int(name))
    n,r,up,L=box(k)
    inst=json.loads(Path('instances',k+'.json').read_text())
    raw=np.load(Path(folder,k+'.npz'))['rows']
    p=dict(np.load(pth))
    p.setdefault('cutoff',np.array(L/2))
    x,u=positions(raw[:8,0],n)
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,n,2)
    psi=build_base(inst)
    sign,logs=jax.jit(psi)(p,z.reshape(len(z),-1)*L)
    h=angular26.harmonics(k)
    def f(x):return h(x).sum()*np.sqrt(r/30)
    pred,grad=jax.jit(jax.vmap(jax.value_and_grad(f)))(x.reshape(len(x),-1))
    a,b=basis(x,k)
    co=models(r)
    B=co['angular']
    err=np.array([abs(pred-a@B).max(),abs(grad-b@B).max()])
    assert err.max()<1.e-8
    F,G,v=mb.changes(z,k,np.zeros(8))
    t=tau50*(r/50)**1.5
    p0=1+r/20
    y=z.copy()
    ld=np.zeros(len(y))
    val=np.asarray(logs)-gauss(z,L,up,r/4)[0]+F@profile(k)
    for step in range(8):
        D,H=fields(y,np.zeros((len(y),2*n)),n/26)[2:4]
        if not step:
            val=val-p0*t*potential(z,L,t)[0][:,2]-L**2/(2*t*p0)*dot(D,D)
            R=u-p0*t*v[:8]-L**2/(p0*t)*mul(H[:8],D[:8])-gauss(x,L,up,r/4)[1]+G[:8]@profile(k)+b@B
        J=np.eye(2*n)+H/8
        sg,l=np.linalg.slogdet(J)
        assert (sg>0).all()
        R=np.linalg.solve(J[:8],R[:,:,None])[:,:,0]
        ld+=l
        y+=D.reshape(y.shape)/8
    val=val+gauss(y,L,up,r/4)[0]
    def screen(v):
        e=v.reshape(len(c),-1)
        a=e[1:]-e[:1]+2*n*np.log(c[1:,None])
        assert np.isfinite(a).all()
        return float(a.max())
    extra=np.asarray(jax.jit(jax.vmap(local(k)))(z))
    stress={key:screen(2*(val+extra@b[:24])+ld) for key,b in co.items()}
    stress['base']=screen(2*np.asarray(logs))
    out=dict(errors=err,stress=stress)
    if not archive:
        Y=y[:8]
        target=val[:8]+a@B
        R+=gauss(Y,L,up,r/4)[1]
        app=angular26.build(inst)
        def ev(q):
            sig,m=app(p,q[None]*L)
            return m[0],sig[0]
        flip=Y.copy()
        flip[:,[0,1]]=flip[:,[1,0]]
        pts=np.concatenate([Y,flip,(Y+.23)%1])
        (logs2,signs),gr=jax.jit(jax.vmap(jax.value_and_grad(ev,has_aux=True)))(pts.reshape(len(pts),-1))
        np.testing.assert_array_equal(signs,np.r_[sign[:8],-sign[:8],sign[:8]])
        delta=np.array([abs(logs2.reshape(3,8)-target).max(),abs(gr[:8]-R).max()])
        assert delta.max()<1.e-6,delta
        out.update(full_errors=delta)
        jax.clear_caches()
        out.update(base=size_checks.checks(k,pth,str(root),dict(primary=p['p'])))
    jax.clear_caches()
    print(name,err,stress,out.get('full_errors'),flush=True)
    return out
if __name__=='__main__':
    for n,k in rt.dev.spin_run.cells.items():mb.cases["testSpin_"+n]=("spin26",k)
    for n in sys.argv[1:]:save(root/('check_'+n+'.json'),verify(n))
