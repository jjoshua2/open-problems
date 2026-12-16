# SPDX-License-Identifier: Apache-2.0
"""Propagate the complete log Hessian forward to compute pointwise kinetic energy."""
from laws import *
from geometry_fields import p
from flow_fit import orbits
from evolve import kernel
from finite_coupled import widths
from nodebase import potential as ewald
import jax
import jax.numpy as j
import importlib.util
jax.config.update('jax_enable_x64',True)
spec=importlib.util.spec_from_file_location('model','path/full5/state.py')
state=importlib.util.module_from_spec(spec)
spec.loader.exec_module(state)
base=state.build_reference(dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.)))
shells=(1,2,4,5,8,9,10,13)
q=np.array([(a,b) for a in range(-4,5) for b in range(-4,5) if a*a+b*b in shells and (a>0 or (a==0 and b>0))])
k=j.asarray(2*np.pi*q)
mask=(np.sum(q*q,axis=1)[:,None]==shells).astype(float)
scale=j.asarray(mask/mask.sum(0))
spin=j.where(j.arange(26)<13,1.,-1.)[:,None]
coef=np.array(json.loads(Path('evolve/split.json').read_text())['a'])
folder=Path('balance')
def first(params,z):
    def f(x):return base(params,x[None]*L)[1][0]+state.log_extra(params,x.reshape(26,2))
    def move(x):
        phase=x.reshape(26,2)@k.T
        c,s=spin*j.cos(phase),spin*j.sin(phase)
        power=k/j.linalg.norm(k,axis=1)[:,None]*(scale@params['flow'])[:,None]
        return x+((s*c.mean(0)-c*s.mean(0))@power).ravel()
    def charge(x):return state.log_extra({'triad':params['charge_delta']},x.reshape(26,2))
    y=move(z)
    inv=j.linalg.inv(jax.jacfwd(move)(z))
    u=inv.T@jax.grad(f)(z)
    h=inv.T@jax.hessian(lambda x:f(x)-u@move(x))(z)@inv
    return y.reshape(26,2),u+jax.grad(charge)(y),h+jax.hessian(charge)(y)
front=jax.jit(jax.vmap(first,in_axes=(None,0)))
def step(t,g,H,third,h=1.):
    x,u,K=t
    inv=np.linalg.inv(np.eye(52)+h*H)
    r=(inv@u[...,None])[...,0]
    return x+h*g.reshape(x.shape),r,inv@(K-h*third(r))@inv
def common(t):
    for _ in range(18):
        x,u,K=t
        flow=lambda v:orbits(x,v,1.5*p/18)
        g,H,_=flow(u)
        t=step(t,g[:,0],H[:,0],lambda v:flow(v)[2][:,0])
    for i in range(8):
        x,u,K=t
        a,b=coef[:2] if i==0 else coef[2:]/7
        _,f,F,_=kernel(x,u,1.)
        _,g,G,_=kernel(x,u,2.)
        t=(x,u-384*np.pi**2*(a*f+2*b*g),K-384*np.pi**2*(a*F+2*b*G))
        t=step(t,g,G,lambda v:kernel(x,v,2.)[3],1.5)
    return extra(t,3,False)
def soft(x,eps=1.e-6):
    # Only this one Hessian uses a finite difference of an analytic gradient.
    def grad(x):return potential(x)[1][:,:,2]
    return grad(x),np.stack([(grad(x+d)-grad(x-d))/(2*eps) for d in (eps*np.eye(52)).reshape(-1,26,2)],axis=2)
def extra(t,n,coulomb):
    for i in range(n):
        x,u,K=t
        g,H,_,f,b=fields(x,u)
        if i==0:
            if coulomb:
                P,M=soft(x)
            else:
                P=b[:,:,0]
                M=sum(a*192*np.pi**2*w*kernel(x,u,w)[2] for a,w in zip(par[6:],widths))
            t=x,u+P+b[:,:,1],K+M+2*square*(H@H+fields(x,g)[2])
        t=step(t,g,H,lambda v:fields(x,v)[2],1./n)
    return t
def local(t):
    x,u,K=t
    return 1.e6*(np.array([ewald(z) for z in x])/(26*L)-(np.trace(K,axis1=1,axis2=2)+dot(u,u))/DEN)
def run(s,ix):
    old=s<648000
    src=out if old else folder
    params=dict(np.load(f'path/full5/scaled_{310052 if s%2 else 685120}.npz'))
    z=np.load(src/f'{s}.npz')['a'].reshape(-1,106)[ix,2:54]
    with np.load(src/f'phys{s}.npz') as d:x,u=d['x'][ix],d['u'][ix]
    records=[]
    for i in range(0,len(ix),8):
        sl=slice(i,i+8)
        t=common(tuple(map(np.asarray,front(params,z[sl]))))
        dx=abs(t[0]-x[sl]).max()
        du=abs(t[1]-u[sl]).max()
        if i==0:print(s,dx,du,time.time()-start,flush=True)
        assert dx<1.e-10 and du<1.e-6
        records.append(np.column_stack([ix[sl],local(t),local(extra(t,5,not old))]))
    r=np.vstack(records)
    if old:
        err=abs(r[:,2]-np.load(src/f'point{s}.npy')[:,0])
        print('finite differences',s,err.max(),flush=True)
        assert err.max()<.01
    np.save(folder/f'point{s}.npy',r)
    print('done',s,r[:,1:].mean(0),time.time()-start,flush=True)
if __name__=='__main__':
    start=time.time()
    for s in test[:2]:run(s,np.arange(50,9600,400))
    for s in [648011,648012]:run(s,np.arange(6,9600,25))
