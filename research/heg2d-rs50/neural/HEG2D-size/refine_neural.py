# SPDX-License-Identifier: Apache-2.0
"""Independent capped-neural transfer on two different maps."""
import refine_test as rt
from refine_lock import *
from angular26 import harmonics
from projected import describe,valid
from audit import diag
import state26,hashlib
k=cell(50)
N,r,up,L=box(k)
params=Path('../bf2_frozen.npz')
inst=json.loads(Path('instances',k+'.json').read_text())
s=1e6/(2*N*L**2)
choices=dict(zero=[0,0],half=[.5,.5],quarter=[.25,.25],full=[1.,1.],reverse=[-.5,-.5],
             vector=[.5,0],shear=[0,.5])
def build(instance,co=(.5,.5)):
    if instance!=inst:raise ValueError('expected 26 balanced at 50')
    fn=state26.build(instance)
    angular=jax.vmap(harmonics(k))
    def inner(p,q):
        sg,log=fn(p,q)
        return sg,log+angular(q/L)@j.asarray(co)*np.sqrt(r/30)
    return state26.state_response.wrap(instance,inner)[0]
def load():
    t=np.load(root/'capped.npz')
    assert str(t['sha'])==hashlib.sha256(params.read_bytes()).hexdigest()
    return t
def direct(x):
    f=harmonics(k)
    def take(y):return f(y)*np.sqrt(r/30)
    a,b=jax.jit(jax.vmap(lambda q:(take(q),jax.jacrev(take)(q))))(x.reshape(len(x),-1))
    return np.asarray(a),np.asarray(b).transpose(0,2,1)
def calc(x,u,g):
    G=features(x,L,r)[1][:,:,ids]@spectral
    R=np.concatenate([(u+G)[:,:,None],g],axis=2)
    y=x.copy()
    ld=np.zeros(len(x))
    for _ in range(8):
        D,H=fields(y,np.zeros_like(u),1.)[2:4]
        J=np.eye(52)+H/8
        sg,l=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=l
        R=np.linalg.solve(J,R)
        y+=D.reshape(y.shape)/8
    return y,ld,R
def measure():
    t=load()
    raw=t['rows'].reshape(-1,106)
    x,u=positions(raw,N)
    f,g=direct(x)
    z=np.vstack([rt.fw.batch(k,raw[i:i+32])[:,[0,4]] for i in range(0,len(raw),32)])
    R=np.vstack([calc(x[i:i+32],u[i:i+32],g[i:i+32])[-1] for i in range(0,len(x),32)])
    lin=2*s*(np.einsum('ni,nij->nj',R[:,:,0],R[:,:,1:])-np.einsum('ni,nij->nj',u,g))
    mode=(abs(np.exp(2j*np.pi*x).mean(1))**2).mean(1).reshape(24,80)
    rh=rhat(mode)
    move=t['rates'][:,0].min()
    out=dict(mode_rhat=rh,move=move)
    for ix,name in enumerate(['base','spectral']):
        B=R[:,:,1:] if ix else g
        data=(z[:,ix].reshape(24,80,2),f,lin*ix,s*(B.transpose(0,2,1)@B))
        arms={b:rt.cost(*data,np.array(a)) for b,a in choices.items()}
        res={b:describe(v) for b,v in arms.items()}
        ok=move>0 and rh<=1.05 and res['zero']['ok']
        if ix:ok=ok and out['base']['arms']['zero']['ok']
        def diff(terms):
            d=diag(list(arms.values()),{list(arms).index(i):v for i,v in terms.items()})
            d['ok_sampling']=bool(ok and all(res[i]['ok'] for i in terms) and valid(d))
            return d
        gains={b:diff({'zero':1,b:-1}) for b in choices if b!='zero'}
        gains['interaction']=diff({'zero':-1,'half':-1,'vector':1,'shear':1})
        d,h=response(*data)
        out[name]=dict(arms=res,gains=gains,d=d,h=h)
        print(name,rh,move,res['zero']['value'],d,h,flush=True)
        for b,a in gains.items():print(b,np.round(a['value'],3),a['ok_sampling'],res.get(b,res['half'])['ess'],flush=True)
    return out
def validate():
    t=load()
    raw=t['rows'][:8,0]
    x,u=positions(raw,N)
    p=dict(np.load(params))
    psi=state26.build(inst)
    def log(q):return psi(p,q[None])[1][0]
    def evaluate(q):
        g=jax.grad(log)(q)
        return g*L,-.5*(j.trace(jax.hessian(log)(q))+g@g)/26
    grad,kin=jax.jit(jax.vmap(evaluate))(x[:4].reshape(4,-1)*L)
    errors=[float(abs(grad-u[:4]).max()),float(abs((kin+raw[:4,1])*1e6-raw[:4,0]).max())]
    jax.clear_caches()
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,N,2)
    sg,v=jax.jit(psi)(p,z.reshape(-1,52)*L)
    errors.append(float(abs(v[:8]-t['log'][:8,0]).max()))
    a,b=direct(z)
    f=features(z,L,r)[0][:,ids]@spectral
    y,ld,R=calc(z,np.zeros((len(z),52)),b)
    stress={}
    for name,co in choices.items():
        for ix in [0,1]:
            e=(2*(v+a@co)+ix*(2*f+ld)).reshape(len(c),-1)
            stress[name+str(ix)]=float((e[1:]-e[:1]+52*np.log(c[1:,None])).max())
    fn=build(inst)
    co=np.array(choices['half'])
    y,_,R=calc(x,u,b[:8])
    def ev(q):
        sig,m=fn(p,q[None]*L)
        return m[0],sig[0]
    flip=y.copy()
    flip[:,[0,1]]=flip[:,[1,0]]
    pts=np.concatenate([y,flip,(y+.23)%1])
    (logs2,signs),gr=jax.jit(jax.vmap(jax.value_and_grad(ev,has_aux=True)))(pts.reshape(len(pts),-1))
    np.testing.assert_array_equal(signs,np.r_[sg[:8],-sg[:8],sg[:8]])
    errors.extend([float(abs(logs2.reshape(3,8)-v[:8]-f[:8]-a[:8]@co).max()),float(abs(gr[:8]-R@np.r_[1,co]).max())])
    print(errors,max(stress.values()),flush=True)
    assert max(errors)<1e-6 and max(stress.values())<0
    return dict(errors=errors,stress=stress)
if __name__=='__main__':
    save(root/'neural.json',measure())
    save(root/'check_neural.json',validate())
