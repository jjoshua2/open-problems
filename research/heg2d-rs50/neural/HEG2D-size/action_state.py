# SPDX-License-Identifier: Apache-2.0
"""Research adapter for filtered trials in square Gamma cells. Use JAX x64."""
import types
from pathlib import Path
import numpy as np
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
import state
from size_checks import build_base
from check_action import builder
from verify_state import build as wrap_quarter
from breadth import bound
def generate(n,polarized=False,rs=30):
    """Single 26/30_close source, full-orbit compensation, no target sampler."""
    if rs!=30:
        if (n,polarized,rs)!=(29,True,35):raise ValueError('outside checked densities')
        import blind35
        return blind35.trial()[:2]
    import breadth,portable,size_rule as sr
    allowed=(29,37) if polarized else (18,26,42,58)
    if n not in allowed:raise ValueError('outside the checked family')
    up=n if polarized else n//2
    k=f'{n}_P_{up}_{n-up}_30'
    inst=dict(instance_id='HEG2D/square_'+k,model='HEG2D',lattice='square',boundary='P',
              n_sites=n,params=dict(rs=30,N_up=up,N_dn=n-up,twist='Gamma'))
    if not polarized:
        p=breadth.project(k)[0]
    else:
        _,p=portable.generate(n,30,True)
        src=sr.source(sr.cells[1])
        m=26
        pure=m*np.pad(sr.load_source(sr.cells[1])['p'],(0,4))
        pure=sr.rpa_charge(k)*np.interp(sr.wave(n),sr.wave(m),pure/sr.rpa_charge(src))/n
        p['p']=.5*(p['p']+pure)
    return inst,p


def build(instance):
    """Takes the same parameters as the portable SJB trial, with cutoff in bohr."""
    p=instance['params']
    n=p['N_up']+p['N_dn']
    r=int(p['rs'])
    if (p['N_up'],p['N_dn'],p['rs'])!=(29,0,35) and (p['rs']!=30 or not ((p['N_up']==p['N_dn'] and n in (18,26,42,58)) or (not p['N_dn'] and n in (29,37)))):
        raise ValueError('outside checked cells')
    assert bound(n)<1
    k=f"{n}_P_{p['N_up']}_{p['N_dn']}_{r}"
    L=r*np.sqrt(n*np.pi)
    shift=jax.vmap(builder(k))
    def augment(inst):
        base=build_base(inst)
        def apply(q,x):
            sign,v=base(q,x)
            return sign,v+shift(x/L)
        return apply
    if n!=18:return wrap_quarter(instance,augment)
    # Extend the six-scale field locally. Keep the inherited 21:74 builder unchanged.
    src=Path('../HEG2D-transfer/state_transfer.py').read_text()
    assert src.count('21<=N<=74')==1
    module=types.ModuleType('small_field')
    exec(src.replace('21<=N<=74','N==18'),module.__dict__)
    # Private namespace for this construction. Never mutate the shared adapter.
    wrap=types.FunctionType(state.wrap.__code__,dict(vars(state),adapter=lambda:module),
                            argdefs=state.wrap.__defaults__)
    custom=types.FunctionType(wrap_quarter.__code__,dict(wrap_quarter.__globals__,wrap=wrap))
    return custom(instance,augment)

def check(name):
    import check_action,action
    from base import fields,positions,box,potential,tau50,mul,gauss,reciprocal
    if name=='blind':import blind35
    inst,p,a=check_action.load(name)
    k=action.cases[name][1]
    n,r,up,L=box(k)
    x,u=positions(a[:2,0],n)
    trial,pnew=generate(n,n==up,r)
    assert inst==trial
    for key in p:
        if key!='p':np.testing.assert_allclose(p[key],pnew[key],rtol=1.e-8,atol=1.e-12)
    from size_eval import delta_fn
    a=np.pad(p['p'],(0,8-len(p['p'])))
    if name in ['29','37','42']:
        import convention
        expected=convention.case(action.cases[name][0])[2]['normalized']
    else:expected=a
    np.testing.assert_allclose(expected,pnew['p'],atol=1.e-10,rtol=0)
    df,dg=delta_fn({'target':pnew['p']},a)(x,k)
    D,H=fields(x,np.zeros_like(u),n/26)[2:4]
    t=tau50*(r/50)**1.5
    c,d=reciprocal(r)[:2]
    v,g=potential(x,L,t)
    shift,grad=action.shifts(x,k)
    f,q=gauss(x,L,up,r/4)
    z=u-c*t*g[:,:,2]-d*L**2/t*mul(H,D)-q+grad[:,:,3]+dg[:,:,0]
    old=build_base(inst)
    sign,w=old(p,x.reshape(2,-1)*L)
    predicted=w-c*t*v[:,2]-d*L**2/(2*t)*np.sum(D*D,axis=1)-f+shift[:,3]+df[:,0]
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
    save('adapter_errors.json',{k:check(k) for k in ('18','26','29','37','42','58','blind')})
