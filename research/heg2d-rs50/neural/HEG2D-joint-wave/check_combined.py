# SPDX-License-Identifier: Apache-2.0
"""Check each packaged state against the original and independent forward map."""
from fit_combined import *
from composite import maps
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
from combined.states.state import build,build_triads,log_extra,push
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
base=jax.jit(build_triads(instance))
test_state=jax.jit(build(instance))
@jax.jit
def forward_kinetic(w,x):
    def log(z):
        return base(w,(z*L)[None])[1][0]+log_extra({'triad':w['charge_delta']},z.reshape(26,2))
    g,h=jax.grad(log)(x),jax.hessian(log)(x)
    p=w['triad_flow']
    a=j.linalg.inv(jax.jacfwd(push)(x,p))
    r=a.T@g
    d=jax.hessian(lambda z:r@push(z,p))(x)
    return -(j.trace(a.T@(h-d)@a)+r@r)/DEN
@jax.jit
def direct_kinetic(w,y):
    log=lambda z:test_state(w,(z*L)[None])[1][0]
    r=jax.grad(log)(y)
    return -(j.trace(jax.hessian(log)(y))+r@r)/DEN
def run():
    rows=[]
    for s,b in [(643021,310052),(643022,685120)]:
        z=np.load(out/f'prep{s}.npz')
        x,u,v=[z[k][::1200] for k in ('x','u','v')]
        F,_=fields(x,v,select(idx))
        for tag,p in dict(np.load(out/'models.npz')).items():
            w=dict(np.load(out/f'states/{tag}_{b}.npz'))
            a,r,t,l,dl=maps(x,u,v,p[12:])
            so,lo=base(w,j.asarray(x.reshape(-1,52)*L))
            perm=a.copy()
            perm[:,[1,2]]=perm[:,[2,1]]
            wrap=a.copy()
            wrap[:,1,0]+=1
            sign,lv=test_state(w,j.asarray(np.vstack([a,perm,wrap,(a+[.23,.37])%1,a[:,:,::-1]]).reshape(-1,52)*L))
            np.testing.assert_array_equal(sign,np.r_[so,-so,so,so,so])
            err=float(abs(lv.reshape(5,-1)-(lo+F@p[:12])).max())
            assert err<1e-8
            diff=[]
            for i in (0,4):
                exp=float(forward_kinetic(w,x[i].ravel()))
                act=float(direct_kinetic(w,a[i].ravel()))
                assert abs(exp-act)<1e-10
                diff.append(abs(exp-act))
            row=dict(seed=s,tag=tag,logpsi=err,kinetic=diff)
            rows.append(row)
            print(row,flush=True)
    (out/'parity.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':run()
