# SPDX-License-Identifier: Apache-2.0
"""Generic positive spectral update for square Gamma cells. Requires JAX x64."""
import json
from pathlib import Path
from math import comb
import numpy as np
import jax
import jax.numpy as j
from jax.scipy.special import erf,erfc
from scipy.special import erfc as erfc_np
from response import matrix
import state_capped26
from state_response import adapter

def neural_base(instance,strength):
    # Preserve the fractional nodes of the 26-electron JAX adapter by rescaling its input.
    p=instance['params']
    if (int(p['N_up']),int(p['N_dn']))!=(13,13):raise ValueError('requires 13 up and 13 down')
    rho=float(p['rs'])/50
    ref=dict(instance,params=dict(p,rs=50))
    base=state_capped26.build(ref)
    scale=np.sqrt(rho)
    change=np.zeros((2,9))
    for i in range(6):
        change[:,1+i]=-np.array([1/3,1])*25*np.sqrt(np.pi*26)*(rho-scale)*(-1)**i*comb(5,i)
    def apply(params,x):
        q={k:j.asarray(v) for k,v in params.items()}
        q['uc']=scale*q['uc']+j.asarray(change)
        q['p']=q['p'].at[:16].multiply(scale)
        q['a']=scale*q['a']
        sign,full=base(q,x/rho)
        if strength==1.:return sign,full
        q['p']=q['p'].at[16].set(0.)
        _,zero=base(q,x/rho)
        return sign,zero+strength*(full-zero)
    return apply

def wrap(instance,base,coefficients,duration=1.):
    if duration not in (.5,1.,1.5,2.):raise ValueError('unsupported duration')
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

def build(instance):
    """Load the unit-duration pilot result, with full cap for the neural cells."""
    p=instance['params']
    n=int(p['N_up'])+int(p['N_dn'])
    rs=float(p['rs'])
    if rs==5 and (p['N_up'],p['N_dn']) in [(21,0),(13,13)]:
        key=f"{n}_P_{p['N_up']}_{p['N_dn']}_5"
        data='plain.json'
        base=adapter(True).build(instance)
    elif rs in (30,40,50):
        key=f'n{int(rs)}_1.0'
        data='neural.json'
        base=neural_base(instance,1.)
    else:raise ValueError('no pilot results for this cell')
    c=json.loads(Path(__file__).with_name(data).read_text())[key]['coefficients']
    return wrap(instance,base,c)
