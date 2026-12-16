# SPDX-License-Identifier: Apache-2.0
"""Projected amplitude on the locked 26/30 -> polarized 29,37 at 25 cells."""
import jax
jax.config.update("jax_enable_x64",True)
import numpy as np
from check_action import builder
from size_checks import build_base
from verify_state import build as wrap_quarter
from breadth import bound
import predict25 as ft

def generate(n):
    if n not in (29,37):raise ValueError('outside checked family')
    return ft.trial(ft.tests['test'+str(n)])[:2]

def build(instance,repair=False):
    """repair=True modifies the parallel determinant and its nodes, without an energy claim."""
    n=instance['params']['N_up']
    inst,_=generate(n)
    if inst!=instance:raise ValueError('outside checked family')
    k=ft.tests['test'+str(n)]
    _,_,b=ft.trial(k)
    a=ft.shell_law.shell(k,b)['rpa']['dlam']
    assert bound(n)<1
    L=25*np.sqrt(n*np.pi)
    shift=jax.vmap(builder(k,boost=3*a))
    def augment(inst):
        if repair:
            from cache import _contact25
            def base(q,x):
                return _contact25.build(dict(inst,cutoff=q['cutoff']))(q,x)
        else:base=build_base(inst)
        def apply(q,x):
            sign,v=base(q,x)
            return sign,v+shift(x/L)
        return apply
    return wrap_quarter(instance,augment)

def check(name):
    import check_action,action
    from base import fields,positions,box,potential,tau50,mul,gauss,reciprocal
    inst,p,a=check_action.load(name)
    k=action.cases[name][1]
    n,r,up,L=box(k)
    x,u=positions(a[:2,0],n)
    trial,pnew=generate(n)
    assert inst==trial
    for key in p:
        np.testing.assert_allclose(p[key],pnew[key],rtol=1.e-8,atol=1.e-12)
    import json
    from pathlib import Path
    lam=json.loads(Path('predicted25.json').read_text())[name]['absolute']
    v0,g0,_=ft.mb.changes(x,k,np.zeros(8))
    coeff=np.array([1,lam,0,0,0])
    shift,grad=v0@coeff,g0@coeff
    D,H=fields(x,np.zeros_like(u),n/26)[2:4]
    t=tau50*(r/50)**1.5
    c,d=reciprocal(r)[:2]
    v,g=potential(x,L,t)
    f,q=gauss(x,L,up,r/4)
    z=u-c*t*g[:,:,2]-d*L**2/t*mul(H,D)-q+grad
    old=build_base(inst)
    sign,w=old(p,x.reshape(2,-1)*L)
    predicted=w-c*t*v[:,2]-d*L**2/(2*t)*np.sum(D*D,axis=1)-f+shift
    y=x.copy()
    for step in range(8):
        if step:D,H=fields(y,np.zeros_like(u),n/26)[2:4]
        z=np.linalg.solve(np.eye(2*n)+H/8,z[...,None])[...,0]
        y+=D.reshape(y.shape)/8
    F,Q=gauss(y,L,up,r/4)
    app=build(inst)
    def evaluate(y):
        value,log=app(pnew,y[None]*L)
        return log[0],value[0]
    val,dz=jax.jit(jax.vmap(jax.value_and_grad(evaluate,has_aux=True)))(y.reshape(2,-1))
    np.testing.assert_array_equal(val[1],sign)
    err=float(abs(val[0]-predicted-F).max())
    derr=float(abs(dz-z-Q).max())
    assert err<1.e-7 and derr<1.e-6
    print(k,err,derr,flush=True)
    jax.clear_caches()
    return dict(log_error=err,gradient_error=derr)
if __name__=='__main__':
    from base import save
    save('adapter25.json',{k:check(k) for k in ft.tests})
