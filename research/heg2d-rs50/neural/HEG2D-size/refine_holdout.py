# SPDX-License-Identifier: Apache-2.0
"""Independent validation of the learned radial kernel with preserved signs."""
from refine_pair import *
import refine_neural as rn
import refine_search as rs

def candidates():
    # Keep the original target even if --sample changes the training trajectories.
    return {key:np.array(value) for key,value in json.loads((root/"pairs.json").read_text()).items()}

def second():
    t=np.load(root/'second.npz')
    assert str(t['sha'])==hashlib.sha256(params.read_bytes()).hexdigest()
    return t
def regenerate():
    # Avoid overwriting any previous numerical bank.
    raw=second()['rows'].reshape(-1,106)
    def one(a):
        x,u=positions(a,N)
        f,g=basis(x,k)
        z=rt.fw.batch(k,a)[:,4]
        R=calc(x,u,g)[-1]
        lin=2*s*(np.einsum('ni,nij->nj',R[:,:,0],R[:,:,1:])-np.einsum('ni,nij->nj',u,g))
        return z,f,lin,s*(R[:,:,1:].transpose(0,2,1)@R[:,:,1:])
    t=[np.vstack(v) for v in zip(*[one(raw[i:i+32]) for i in range(0,len(raw),32)])]
    t[0]=t[0].reshape(24,80,2)
    np.savez('.refine-cache/second.npz',**dict(zip('zalh',t)))

def directions():
    return dict(candidates(),half_angular=models(50)['half'])
def assess(t,raw):
    z=t[0]
    X=raw['rows']
    x=X[:,:,2:54].reshape(24,80,N,2)
    mode=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    rh=rhat(mode)
    move=raw['rates'][:,0].min()
    base=np.stack([np.zeros_like(mode),X[:,:,0]],axis=-1)
    arms=dict(base=describe(base),spectral=describe(z))
    ok=move>0 and rh<=1.05 and all(d['ok'] for d in arms.values())
    out={}
    d,H=response(*t)
    print('base/spectral',arms['base']['value'],arms['spectral']['value'],move,rh)
    for name,b in directions().items():
        v=cost(*t,b)
        arms[name]=describe(v)
        g=diag([z,v],{0:1,1:-1})
        g['ok_sampling']=bool(ok and valid(g) and arms[name]['ok'])
        g['metric']=[-d@b,b@H@b]
        out[name]=g
        print(name,np.round(g['value'],4),g['ok_sampling'],arms[name]['ess'],g['metric'],flush=True)
    return dict(arms=arms,gains=out,mode_rhat=rh,move=move)
def make(instance,coeff):
    if instance!=inst:raise ValueError('expected 26 balanced at 50')
    fn=state26.build(instance)
    i,l=np.triu_indices(26,1)
    def change(x):
        y=x.reshape(N,2)
        z=(L/(np.pi*r))**2*j.sum(j.sin(j.pi*(y[i]-y[l]))**2,axis=1)
        return j.exp(-z[:,None]/j.asarray(widths)**2).sum(0)@coeff
    def inner(p,q):
        sig,log=fn(p,q)
        return sig,log+jax.vmap(change)(q/L)
    return state26.state_response.wrap(instance,inner)[0]
def build(instance):
    b=np.array(json.loads((root/'pairs.json').read_text())['pair'])
    assert np.all(b[6:]==0)
    return make(instance,b[:6])
def validate(raw,full):
    p=dict(np.load(params))
    a=raw['rows'][:8,0]
    x,u=positions(a,N)
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,N,2)
    fn=state26.build(inst)
    sign,v=jax.jit(fn)(p,z.reshape(-1,52)*L)
    f=features(z,L,r)[0][:,ids]@spectral
    _,ld,_=calc(z,np.zeros((len(z),52)),np.zeros((len(z),52,1)))
    F=np.asarray(jax.jit(jax.vmap(local(k)))(z))
    stress={}
    for key,b in dict(directions(),spectral=np.zeros(32),base=np.zeros(32)).items():
        e=(2*(v+F@b[:24])+(key!='base')*(2*f+ld)).reshape(len(c),-1)
        stress[key]=float((e[1:]-e[:1]+52*np.log(c[1:,None])).max())
    print('pressure',stress,flush=True)
    if not full:return dict(stress=stress)
    log=lambda q:fn(p,q[None])[1][0]
    def der(q):
        g=jax.grad(log)(q)
        return g*L,-.5*(j.trace(jax.hessian(log)(q))+g@g)/26
    g,T=jax.jit(jax.vmap(der))(x[:4].reshape(4,-1)*L)
    errors=[float(abs(v[:8]-raw['log'][:8,0]).max()),float(abs(g-u[:4]).max()),float(abs(1e6*(T+a[:4,1])-a[:4,0]).max())]
    jax.clear_caches()
    B=candidates()['pair']
    y,_,R=calc(x,u,(basis(x,k)[1]@B)[:,:,None])
    app=build(inst)
    def one(q):
        sg,m=app(p,q[None]*L)
        return m[0],sg[0]
    flip=y.copy()
    flip[:,[0,1]]=flip[:,[1,0]]
    pts=np.concatenate([y,flip,(y+.23)%1])
    (vals,sg),grad=jax.jit(jax.vmap(jax.value_and_grad(one,has_aux=True)))(pts.reshape(len(pts),-1))
    np.testing.assert_array_equal(sg,np.r_[sign[:8],-sign[:8],sign[:8]])
    errors.extend([float(abs(vals.reshape(3,8)-v[:8]-f[:8]-F[:8]@B[:24]).max()),float(abs(grad[:8]-R.sum(2)).max())])
    print(errors,flush=True)
    assert max(errors)<1e-6
    return dict(stress=stress,errors=errors)
if __name__=='__main__':
    regenerate()
    for label,raw in [('neural',load()),('second',second())]:
        save(root/(label+'_paired.json'),assess(rt.dev.load(label),raw))
        save(root/('check_pair_'+label+'.json'),validate(raw,label=='second'))
