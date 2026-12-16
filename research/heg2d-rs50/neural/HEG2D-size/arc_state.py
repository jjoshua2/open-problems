# SPDX-License-Identifier: Apache-2.0
"""Capped 26/50, extended durations. Adapted from HEG2D-response/state.py."""
from arc_score import *
from state import matrix,adapter,erfc_np,erfc,erf
import state26
def wrap(instance,base,coefficients,duration=1.):
    if duration not in (2.,2.5,3.,3.5,4.,4.5,5.):raise ValueError('unsupported duration')
    p,q,r,s=coefficients
    eig=np.linalg.eigvalsh(matrix(coefficients))
    if eig.min() < -1.e-9 or eig.max()>5+1.e-9 or not 0<=p<=5:raise ValueError('outside spectral constraints')
    pr=instance['params']
    n=int(pr['N_up'])+int(pr['N_dn'])
    rs=float(pr['rs'])
    L=rs*np.sqrt(np.pi*n)
    t=(np.pi*26*50**2/(2*5382.305237705831))*(rs/50)**1.5
    alpha=L/(4*np.sqrt(t))
    _,_,_,field=adapter().wrap(instance,base)
    def D(x):return field(x)[0]
    i,k=np.triu_indices(n,1)
    images=j.array([(a,b) for a in range(-2,3) for b in range(-2,3) if a or b])
    modes=np.array([(a,b) for a in range(8) for b in range(-7,8) if a or b>0])
    hn=np.linalg.norm(modes,axis=1)
    weights=j.asarray(erfc_np(np.pi*hn/3.5)/hn)
    def amplitude(x):
        if p==q==r==s==0.:return j.array(0.,dtype=x.dtype)
        y=x.reshape(n,2)
        d=y[i]-y[k]
        d=d-j.round(d)
        sep=j.linalg.norm(d,axis=1)
        rim=j.linalg.norm(d[:,None,:]+images[None,:,:],axis=2)
        real=j.sum((erf(alpha*sep)-erf(3.5*sep))/sep)+j.sum(erfc(3.5*rim)/rim)
        phase=2*j.pi*(y@modes.T)
        rho2=j.cos(phase).sum(0)**2+j.sin(phase).sum(0)**2
        P=-t*(real+weights@(rho2-n))/L
        g=D(x)
        cost=q*(g@g)
        if r!=0. or s!=0.:
            H=jax.jacfwd(D)(x)
            v=j.linalg.solve(j.eye(2*n)+16*(H.T@H),g)
            cost+=g@(r*v+s*(H@v))
        return duration*(p*P-L**2/(2*t)*cost)
    steps=int(duration*8)
    def forward(x):return jax.lax.fori_loop(0,steps,lambda i,z:z+D(z)/8,x)
    @jax.custom_jvp
    def recover(y):
        def invert(_,target):
            def step(state):
                m,x,_=state
                z=target-D(x)/8
                return m+1,z,j.max(j.abs(z-x))
            def more(state):return (state[0]<160)&(state[2]>2.e-15)
            _,x,err=jax.lax.while_loop(more,step,(0,target,j.array(1.,dtype=y.dtype)))
            return j.where(err<1.e-12,x,j.nan)
        return jax.lax.fori_loop(0,steps,invert,y)
    @recover.defjvp
    def derivative(primals,tangents):
        x=recover(primals[0])
        return x,j.linalg.solve(jax.jacfwd(forward)(x),tangents[0])
    def apply(params,y):
        x=jax.vmap(recover)(y/L)
        sign,l=base(params,x*L)
        return sign,l+jax.vmap(amplitude)(x)
    return apply
def spec(name):
    dense=name=='dense'
    inst=dict(prev.inst,params=dict(prev.inst['params'],rs=36),instance_id='HEG2D/square_26_P_13_13_36') if dense else prev.inst
    t=.72 if dense else 1.
    orig=state26.build(prev.inst)
    def fn(p,x):return orig(p,x/t)
    return inst,prev.L*t,fn

def build(instance,steps=20,tag='fit',name='fresh'):
    inst,L,base=spec(name)
    if instance!=inst:raise ValueError('wrong instance')
    b=np.array(locked(name)['pred'][str(steps)][tag]['b'])
    assert not np.any(b[10:])
    a=j.asarray(b[4:10])
    i,h=np.triu_indices(26,1)
    def add(q):
        z=q.reshape(26,2)/L
        r2=(26/np.pi)*j.sum(j.sin(j.pi*(z[i]-z[h]))**2,axis=1)
        return j.exp(-r2[:,None]/j.asarray(widths)**2).sum(0)@a
    def inner(p,q):
        sig,v=base(p,q)
        return sig,v+jax.vmap(add)(q)
    return wrap(instance,inner,b[:4]*8/steps,steps/8)
