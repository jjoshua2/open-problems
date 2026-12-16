# SPDX-License-Identifier: Apache-2.0
"""Retrospective check on the older 16-step candidate using only local-chain draws."""
from refine_holdout import *
from candidate import long
import state
def build(instance):
    if inst!=instance:raise ValueError('26/50 only')
    base=state26.build(inst)
    b=j.asarray(candidates()['pair'][:6])
    def inner(p,q):
        sig,log=base(p,q)
        f=jax.vmap(local(k))(q/L)
        return sig,log+f[:,:6]@b
    return state.wrap(instance,inner,long,2.)
def batch(raw):
    x,u=positions(raw,N)
    y=x.copy()
    F,G=features(x,L,50)
    f,g=F[:,ids]@(2*long),G[:,:,ids]@(2*long)
    b=candidates()['pair']
    a,h=basis(x,k)
    R=np.stack([u+g,h@b],axis=2)
    ld=np.zeros(len(x))
    div=ld.copy()
    v=u.copy()
    for j0 in range(16):
        D,H,T=fields(y,v,1.)[2:5]
        J=np.eye(52)+H/8
        sg,l=np.linalg.slogdet(J)
        assert (sg>0).all()
        ld+=l
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        R=inv@R
        v=mul(J,v)
        y+=D.reshape(x.shape)/8
    e=raw[:,0]+1e6*(energy(y,L)-energy(x,L))+s*(div-dot(u,u))
    def calc_arm(t):
        w=R[:,:,0]+t*R[:,:,1]
        return np.column_stack([ld+2*(f+t*(a@b)),e+s*(dot(w,w)-2*dot(u,g+t*(h@b)))])
    return np.stack([calc_arm(0),calc_arm(1)],axis=1),y,R.sum(2),f+a@b
def measure(t):
    rows=t['rows'].reshape(-1,106)
    z=np.vstack([batch(rows[i:i+32])[0] for i in range(0,len(rows),32)]).reshape(24,80,2,2)
    arms=[describe(v) for v in z.transpose(2,0,1,3)]
    gain=diag([z[:,:,0],z[:,:,1]],{0:1,1:-1})
    start=assess_base(t)
    ok=all(a['ok'] for a in arms) and valid(gain) and start
    print('long',gain['value'],[v['value'] for v in arms],[v['ess'] for v in arms],ok,flush=True)
    return dict(arms=arms,gain=gain,ok_sampling=bool(ok))
def assess_base(t):
    X=t['rows']
    mode=(abs(np.exp(2j*np.pi*X[:,:,2:54].reshape(24,80,N,2)).mean(2))**2).mean(2)
    return describe(np.stack([mode*0,X[:,:,0]],axis=2))['ok'] and rhat(mode)<=1.05 and t['rates'][:,0].min()>0
def validate_long(t):
    raw=t['rows'][:8,0]
    p=dict(np.load(params))
    x=positions(raw,N)[0]
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    z=(.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,N,2)
    sig,v=jax.jit(state26.build(inst))(p,z.reshape(-1,52)*L)
    f=features(z,L,r)[0][:,ids]@(2*long)
    a=np.asarray(jax.jit(jax.vmap(local(k)))(z))@candidates()['pair'][:24]
    ld=np.zeros(len(z))
    for _ in range(16):
        D,H=fields(z,np.zeros((len(z),52)),1.)[2:4]
        sg,l=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        ld+=l
        z+=D.reshape(z.shape)/8
    stress={}
    for key,b in [('start',0),('pair',1)]:
        e=(2*(v+f+b*a)+ld).reshape(len(c),-1)
        stress[key]=float((e[1:]-e[:1]+52*np.log(c[1:,None])).max())
    _,y,grad,change=batch(raw)
    app=build(inst)
    def fn(q):
        sg,m=app(p,q[None]*L)
        return m[0],sg[0]
    (vals,signs),gr=jax.jit(jax.vmap(jax.value_and_grad(fn,has_aux=True)))(y.reshape(len(y),-1))
    np.testing.assert_array_equal(signs,sig[:8])
    err=[float(abs(vals-v[:8]-change).max()),float(abs(gr-grad).max())]
    print(stress,err,flush=True)
    assert max(err)<1e-6
    return dict(stress=stress,errors=err)
if __name__=='__main__':
    for label,t in [('neural',load()),('second',second())]:
        save(root/('long_'+label+'.json'),measure(t))
        save(root/('check_long_'+label+'.json'),validate_long(t))
