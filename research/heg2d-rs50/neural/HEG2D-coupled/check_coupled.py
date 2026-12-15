# SPDX-License-Identifier: Apache-2.0
"""Sign and log symmetries, angular derivative, Jacobian and local kinetic consistency."""
from eval_coupled import *
from move import L
import importlib.util,jax
import jax.numpy as j
jax.config.update('jax_enable_x64',True)
def verify(tag):
    spec=importlib.util.spec_from_file_location('state',here/tag/'state.py')
    state=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(state)
    instance=dict(model='HEG2D',lattice='square',params=dict(N_up=13,N_dn=13,rs=50.))
    base=jax.jit(state.build_split(instance))
    trial=jax.jit(state.build(instance))
    info=config('compressed' if tag in ['rank','motion','weak'] else tag)
    a=np.array(info['pars'][tag if tag in ['rank','motion','weak'] else 'all']['a'])
    p=np.array(info['p'])
    n=info['n']
    @jax.jit
    def gradient(w,y):
        return jax.grad(lambda z:trial(w,(z*L)[None])[1][0])(y)
    @jax.jit
    def kinetic(x,y):
        # Use a smooth test amplitude on the input to isolate this inverse's Hessian.
        f=lambda z:state.angular(z)+j.sin(2*j.pi*z).sum()
        J=jax.jacfwd(state.advance)(x)
        B=j.linalg.inv(J)
        r=B.T@jax.grad(f)(x)
        H=jax.hessian(lambda z:f(z)-r@state.advance(z))(x)
        l=lambda z:f(state.recover(z))
        k1=-(j.trace(B.T@H@B)+r@r)/DEN
        k2=-(j.trace(jax.hessian(l)(y))+j.sum(jax.grad(l)(y)**2))/DEN
        return k1,k2
    rows=[]
    for s,b in zip(fresh[:2],[310052,685120]):
        w=dict(np.load(here/tag/f'scaled_{b}.npz'))
        x,u,v,*_=block(get(s),slice(10,9600,1200))
        U,g,h,_=fields(x,v)
        F,G=amplitudes(U,g,h)
        F[:,:M]-=2*np.pi-13.
        amp=F@a
        r=u+np.einsum('npi,p->ni',G,a)
        y=x.copy()
        for t in range(n):
            m,H,D=stepkernel(y,v,p/n)
            r=np.linalg.solve(np.eye(52)+H,r[...,None])[...,0]
            y+=m.reshape(x.shape)
        xf=x.reshape(-1,52)
        yf=y.reshape(-1,52)
        np.testing.assert_allclose(jax.vmap(state.advance)(xf),yf,rtol=0,atol=1.e-13)
        sign0,l=base(w,xf*L)
        perm=y.copy();perm[:,[1,2]]=perm[:,[2,1]]
        wrap=y.copy();wrap[:,3,0]+=1
        variants=np.vstack([y,perm,wrap,(y+[.29,.23])%1,y[:,:,::-1]])
        sign,log=trial(w,variants.reshape(-1,52)*L)
        np.testing.assert_array_equal(sign,np.r_[sign0,-sign0,sign0,sign0,sign0])
        err=float(np.max(abs(log.reshape(5,-1)-(l+amp))))
        assert err<1.e-8,err
        graderr=float(np.max(abs(gradient(w,yf[0])-r[0])))
        assert graderr<1e-7,graderr
        k1,k2=kinetic(xf[0],yf[0])
        assert abs(k1-k2)<1.e-10
        rows.append(dict(seed=s,log=err,grad=graderr,test_kinetic=float(abs(k1-k2)),bound=float(bound(p)/n)))
        print(tag,rows[-1],flush=True)
    (here/tag/'checks.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':
    for tag in sys.argv[1:]:verify(tag)
