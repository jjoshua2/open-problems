# SPDX-License-Identifier: Apache-2.0
"""Cross-check exported Coulomb wavefunctions against the forward model."""
import shutil
from laws import *
import importlib.util
import jax
import jax.numpy as j
jax.config.update('jax_enable_x64',True)
instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))

def verify(n):
    assert n==11
    par[:6]=1.75*np.array(json.loads((out/'projection.json').read_text())['stein'][0])
    src=out/'coulomb4_5'
    dest=Path('balance/projected175')
    dest.mkdir(exist_ok=True)
    header,tail=(src/'state.py').read_text().split('# Extra step.')
    _,body=tail.split('TIME=',1)
    body=body.replace('D=5.*','D=11.*').replace('-(STEPS/5.)*','-1.*')
    text=header+'# Projected charge velocity over one time unit.\nMOTION='+repr((par[:6]/n).tolist())+'\nSTEPS=11\nTIME='+body
    (dest/'state.py').write_text(text)
    for model in src.glob('scaled_*.npz'):shutil.copyfile(model,dest/model.name)

    spec=importlib.util.spec_from_file_location('state',dest/'state.py')
    state=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    base=jax.jit(state.compact_build(instance))
    f=jax.jit(state.build(instance))
    gradient=jax.jit(jax.grad(lambda z,p:f(p,z[None]*L)[1][0]))
    @jax.jit
    def kinetic(x,y):
        r=lambda z:state.angular(z)+j.sin(2*j.pi*z).sum()
        J=jax.jacfwd(state.advance)(x)
        B=j.linalg.inv(J)
        u=B.T@jax.grad(r)(x)
        H=jax.hessian(lambda z:r(z)-u@state.advance(z))(x)
        log=lambda z:r(state.recover(z))
        k1=-(j.trace(B.T@H@B)+u@u)/DEN
        k2=-(j.trace(jax.hessian(log)(y))+j.sum(jax.grad(log)(y)**2))/DEN
        return k1,k2
    checks={}
    for s,b in zip(dev[:2],[310052,685120]):
        p=dict(np.load(dest/f'scaled_{b}.npz'))
        with np.load(f'path/phys{s}.npz') as z:x,u,v=[z[k][10::1200] for k in ['x','u','v']]
        x0=x.copy().reshape(-1,52)
        for i in range(n):
            g,H,D,F,B=fields(x,v)
            if i==0:
                a,da=potential(x)
                amp=1.*(a[:,2]+F[:,1])
                u=u+1.*(da[:,:,2]+B[:,:,1])
            x=x+(1./n)*g.reshape(x.shape)
            u=np.linalg.solve(np.eye(52)+(1./n)*H,u[...,None])[...,0]
        y=x.reshape(-1,52)
        sign,l=base(p,x0*L)
        perm=x.copy();perm[:,[1,2]]=perm[:,[2,1]]
        wrap=x.copy();wrap[:,3,0]+=1
        yy=np.vstack([x,perm,wrap,(x+[.29,.23])%1,x[:,:,::-1]])
        st,q=f(p,yy.reshape(-1,52)*L)
        np.testing.assert_array_equal(st,np.r_[sign,-sign,sign,sign,sign])
        err=float(np.max(abs(q.reshape(5,-1)-(l+amp))))
        graderr=float(np.max(abs(gradient(y[0],p)-u[0])))
        k1,k2=kinetic(x0[0],y[0])
        print(n,s,err,graderr,float(abs(k1-k2)),flush=True)
        assert err<1.e-8 and graderr<1.e-7 and abs(k1-k2)<1.e-10
        checks[s]=dict(log=err,grad=graderr,test_kinetic=float(abs(k1-k2)))
    (dest/'checks.json').write_text(json.dumps(checks,indent=2))

if __name__=='__main__':
    for n in map(int,sys.argv[1:]): verify(n)
