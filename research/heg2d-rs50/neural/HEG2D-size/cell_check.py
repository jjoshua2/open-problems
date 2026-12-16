# SPDX-License-Identifier: Apache-2.0
"""Independent square regression, symmetry, derivative, Ewald and compression tests."""
from cell_bank import *
def probes(name):
    tri,r,a,sh,p,_=source(name)
    A,R=geometry(tri)[:2]
    x,u=positions(a[:8,0],26)
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=A.sum(0)*.5
    pts=(z+scales[:,None,None,None]*(x-z)).reshape(-1,26,2)
    def pressure(v):
        d=v.reshape(-1,8)
        y=d[1:]-d[:1]+52*np.log(scales[1:,None])
        assert np.isfinite(y).all()
        return y.max()
    log=[]
    errors={}
    angle=np.pi/(3 if tri else 2)
    rot=np.array([[np.cos(angle),np.sin(angle)],[-np.sin(angle),np.cos(angle)]])
    move=x.copy()
    move[:,2]+=A[0]-2*A[1]
    flip=x.copy()
    flip[:,[0,1]]=flip[:,[1,0]]
    test=np.concatenate([x,x@rot,move,flip,x+.151])
    L=r*np.sqrt(np.pi*26)
    for guide in (False,True):
        fn=state(tri,r,(name if not tri else not name.startswith("trishort")) if guide else False)
        f=jax.jit(jax.vmap(fn))
        sg,v=map(np.asarray,f(test))
        np.testing.assert_array_equal(sg,np.r_[sg[:8],sg[:8],sg[:8],-sg[:8],sg[:8]])
        errors['symmetry_'+str(guide)]=abs(v.reshape(5,-1)-v[:8]).max()
        log.append(np.asarray(f(pts)[1]))
        if not guide:
            def local(q):
                g=lambda y:fn(y)[1]
                grad=jax.grad(g)(q)
                return grad,-.5*(grad@grad+j.trace(jax.hessian(g)(q)))/(26*L*L)
            g,t=map(np.asarray,jax.jit(jax.vmap(local))(x.reshape(8,-1)))
            errors['grad']=abs(g-u).max()
            errors['energy']=abs(1e6*(t+ewald(x,tri)/(26*L))-a[:8,0,0]).max()
    errors['guide']=abs(log[1][:8]-log[0][:8]-sh[:8,0]).max()
    errors['ewald']=abs(ewald(x,tri)-ewald(x,tri,2.9)).max()
    P=dict(base=pressure(2*log[0]),proposal=pressure(2*log[1]))
    F,G=features(pts,tri,r)
    errors['feature_symmetry']=abs(features(test,tri,r)[0].reshape(5,8,-1)-F[:8]).max()
    direction=np.random.default_rng(330).normal(size=x.shape)/10
    h=1e-6
    diff=(features(x+h*direction,tri,r)[0]-features(x-h*direction,tri,r)[0])/(2*h)
    errors['feature_grad']=abs(np.einsum('ijk,ij->ik',G[:8],direction.reshape(8,-1))-diff).max()
    y=pts.copy()
    ld=np.zeros(len(pts))
    def press(m,b):return pressure(2*(log[0]+F@b)+ld)
    arms=np.load(root/(name+'_arms.npz'))
    for m in range(1,33):
        d,H,_=tensor(tri)(y,np.zeros((len(pts),52)))
        sg,l=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        ld+=l
        y+=d.reshape(y.shape)/8
        if f's{m}_4' in arms:
            for i in [4,8]:P[f's{m}_{i}']=press(m,np.pad(spectral*i/8,(0,36)))
        if f'{m}_fit' in arms:
            for key in ('old','spectral','pair','fit'):P[f'{m}_{key}']=press(m,vector(r,m,key))
    if name=='hold':
        errors['sampler_log']=abs(np.load(root/'hold.npz')['log'][:8,0]-log[1][:8]).max()
    if not tri and name!='hold':
        old=np.load('arc/'+name+'_arms.npz')
        errors['square_arms']=max(abs(old[k]-arms[k]).max() for k in arms if k in old and (name!='fresh' or k.endswith('_old')))
    print(name,errors,max(P.values()),flush=True)
    assert max(errors.values())<1.e-6 and max(P.values())<0
    return dict(errors=errors,pressure=P)
if __name__=='__main__':
    for name in sys.argv[1:]:save(root/(name+'_checks.json'),probes(name))
