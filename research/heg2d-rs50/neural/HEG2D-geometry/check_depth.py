# SPDX-License-Identifier: Apache-2.0
"""Compare each inverse adapter to derivatives of its forward transformation."""
import importlib
from geometry_fields import *
from composite import maps
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
def verify(n):
    state=importlib.import_module(f'geometry.steps{n}.state')
    instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
    base=jax.jit(state.build_triads(instance))
    trial=jax.jit(state.build(instance))
    @jax.jit
    def energies(w,x,y):
        def log0(z):
            return base(w,(z*L)[None])[1][0]+state.log_extra({'triad':w['charge_delta']},z.reshape(26,2))
        g,h=jax.grad(log0)(x),jax.hessian(log0)(x)
        f=lambda z:state.push(z,w['triad_flow'])
        a=j.linalg.inv(jax.jacfwd(f)(x))
        r=a.T@g
        d=jax.hessian(lambda z:r@f(z))(x)
        kin=-(j.trace(a.T@(h-d)@a)+r@r)/DEN
        log=lambda z:trial(w,(z*L)[None])[1][0]
        t=jax.grad(log)(y)
        return kin,-(j.trace(jax.hessian(log)(y))+t@t)/DEN
    rows=[]
    for s,b in zip(fresh,[310052,685120]):
        z=np.load(src(s))
        x,u,v=[z[k][::1200] for k in ('x','u','v')]
        F,_=fields(x,v,select(idx))
        mapped=maps(x,u,v,p*n/12,steps=n)[0]
        for name in ['scaled','increment']:
            w=dict(np.load(results/f'steps{n}/{name}_{b}.npz'))
            so,lo=base(w,j.asarray(x.reshape(-1,52)*L))
            perm=mapped.copy()
            perm[:,[1,2]]=perm[:,[2,1]]
            wrap=mapped.copy()
            wrap[:,1,0]+=1
            variants=np.vstack([mapped,perm,wrap,(mapped+[.21,.31])%1,mapped[:,:,::-1]])
            sign,lv=trial(w,j.asarray(variants.reshape(-1,52)*L))
            np.testing.assert_array_equal(sign,np.r_[so,-so,so,so,so])
            err=float(abs(lv.reshape(5,-1)-(lo+F@w['charge_delta'])).max())
            assert err<1e-8
            k1,k2=energies(w,x[0].ravel(),mapped[0].ravel())
            assert abs(k1-k2)<1e-10
            row=dict(steps=n,seed=s,tag=name,logpsi=err,kinetic=float(abs(k1-k2)))
            rows.append(row)
            print(row,flush=True)
    (results/f'steps{n}/checks.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':verify(int(sys.argv[1]))
