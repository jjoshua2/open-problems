# SPDX-License-Identifier: Apache-2.0
"""Change the sampling measure once. Compare four fixed physical targets."""
from refine_proposal import *
import refine_long as old16
def data():
    t=np.load(root/'tilt.npz')
    assert str(t['sha'])==hashlib.sha256(params.read_bytes()).hexdigest()
    return t
def coef():return np.array(json.loads((root/'proposal.json').read_text())['co'])
def block(raw):
    a=old16.batch(raw)[0]
    x,u=positions(raw,N)
    g=basis(x,k)
    b=candidates()['pair']
    f=g[0]@b
    h=g[1]@b
    z=rt.fw.batch(k,raw)[:,4]
    R=calc(x,u,h[:,:,None])[-1]
    w=z.copy()
    w[:,0]+=2*f
    w[:,1]+=s*(2*dot(R[:,:,0],R[:,:,1])+dot(R[:,:,1],R[:,:,1])-2*dot(u,h))
    out=np.concatenate([a,z[:,None],w[:,None]],axis=1)
    out[:,:,0]-=2*(charges(x)@coef())[:,None]
    return out
def compute(t):
    raw=t['rows'].reshape(-1,106)
    return np.vstack([block(raw[i:i+32]) for i in range(0,len(raw),32)]).reshape(24,80,4,2)
def report(t,v):
    x=t['rows'][:,:,2:54].reshape(24,80,26,2)
    mode=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    rh=rhat(mode)
    move=t['rates'][:,0].min()
    prop=describe(np.stack([np.zeros_like(mode),t['proposal']],axis=-1))
    z=v.transpose(2,0,1,3)
    arms=[describe(u) for u in z]
    def gain(i,j):
        a=diag(z,{i:1,j:-1})
        a['ok_sampling']=bool(rh<=1.05 and move>0 and prop['ok'] and arms[i]['ok'] and arms[j]['ok'] and valid(a))
        return a
    d={name:gain(i,j) for name,i,j in [('pair16',0,1),('pair8',2,3),('long',2,0),('long_paired',3,1),('total',2,1)]}
    print('prop',rh,move,prop,flush=True)
    for m in arms:print(m['value'],m['ess'],m['peak'],m['rhat'],m['split_z'],m['ok'],flush=True)
    for name,a in d.items():print(name,a['value'],a['ok_sampling'],a['split_z'],flush=True)
    return dict(arms=arms,gains=d,proposal=prop,mode_rhat=rh,move=move)
def verify(t):
    p=dict(np.load(params))
    q={**p,'p':p['p'].copy()}
    q['p'][:8]+=coef()
    fn=state26.build(inst)
    x,u=positions(t['rows'][:8,0],N)
    log=lambda y:fn(q,y[None])[1][0]
    def kinetic(y):
        g=jax.grad(log)(y)
        return -.5*(g@g+j.trace(jax.hessian(log)(y)))/N
    T=jax.jit(jax.vmap(kinetic))(x[:4].reshape(4,-1)*L)
    err=[float(abs(1e6*(T+t['rows'][:4,0,1])-t['proposal'][:4,0]).max())]
    jax.clear_caches()
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,N,2)
    apply=jax.jit(fn)
    sig,a=apply(p,z.reshape(-1,52)*L)
    sg,b=apply(q,z.reshape(-1,52)*L)
    np.testing.assert_array_equal(sg,sig)
    err.extend([float(abs(b-a-charges(z)@coef()).max()),float(abs(b[:8]-t['log'][:8,0]).max())])
    def press(y):
        e=y.reshape(len(c),-1)
        return float((e[1:]-e[:1]+52*np.log(c[1:,None])).max())
    stress=dict(tilt=press(2*b),base=press(2*a))
    F=features(z,L,50)[0][:,ids]
    f=np.asarray(jax.jit(jax.vmap(local(k)))(z))@candidates()['pair'][:24]
    ld=np.zeros(len(z))
    for i in range(16):
        D,H=fields(z,np.zeros((len(z),52)),1.)[2:4]
        signs,l=np.linalg.slogdet(np.eye(52)+H/8)
        assert (signs>0).all()
        ld+=l
        z+=D.reshape(z.shape)/8
        if i in (7,15):
            for j0 in (0,1):
                stress[str(i+1)+'_'+str(j0)]=press(2*(a+F@(spectral if i==7 else 2*long)+j0*f)+ld)
    print(err,stress,flush=True)
    assert max(err)<1e-6 and max(stress.values())<0
    return dict(errors=err,stress=stress)
if __name__=='__main__':
    t=data()
    v=compute(t)
    np.savez_compressed(root/'tilt_arms.npz',z=v)
    save(root/'tilt.json',report(t,v))
    save(root/'check_tilt.json',verify(t))
