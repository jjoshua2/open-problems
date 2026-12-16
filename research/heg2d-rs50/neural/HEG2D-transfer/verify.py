# SPDX-License-Identifier: Apache-2.0
"""Check the independent JAX wavefunction against the forward C++ series."""
from common import *
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as j
import state_transfer,state_ext_nj,state_ext_lean
from transport import energy
import sys
def verify(s):
    n,rs,L=dims(s)
    neural=s in ['42_P_21_21_50','37_P_37_0_75']
    base=(state_ext_nj if neural else state_ext_lean).build
    inst=json.loads(Path(f'instances/HEG2D_square_{s}.json').read_text())
    params=dict(np.load(f'states/square_{s}/params.npz'))
    apply,push,recover,field=state_transfer.wrap(inst,base(inst))
    apply=(state_transfer.build_neural if neural else state_transfer.build)(inst)
    data=np.load(root/f'fresh{s}.npz')['rows'][0,:4]
    x=data[:,2:2+2*n].copy().reshape(-1,n,2)
    u=data[:,2+2*n:].copy()
    y=x.copy()
    for step in range(8):
        f,b,g,H,_=fields(y,u,n/26)
        if not step:
            F,B=features(f,b,g,H,n/26,np.sqrt(rs/50))
            u+=B@seedpar
        u=np.linalg.solve(np.eye(2*n)+H/8,u[...,None])[...,0]
        y+=g.reshape(x.shape)/8
    inv=np.array(jax.jit(jax.vmap(recover))(y.reshape(-1,n*2)))
    err=float(abs(inv-x.reshape(-1,2*n)).max())
    sign,logs=jax.jit(base(inst))(params,x.reshape(-1,2*n)*L)
    perm=y.copy()
    perm[:,[1,2]]=perm[:,[2,1]]
    shifted=y.copy()
    shifted[:,1,0]+=1
    vals=np.vstack([y,perm,(y+[.25,.15])%1.,shifted])
    s1,l1=jax.jit(apply)(params,vals.reshape(-1,2*n)*L)
    np.testing.assert_array_equal(s1,np.r_[sign,-sign,sign,sign])
    logerr=float(abs(l1.reshape(4,-1)-logs-F@seedpar).max())
    def log(z):return apply(params,z[None]*L)[1][0]
    z=y[0].ravel()
    grad=jax.jit(jax.grad(log))(z)
    graderr=float(abs(grad-u[0]).max())
    print(s,err,logerr,graderr,flush=True)
    assert err<1.e-11 and logerr<1.e-8 and graderr<1.e-6
    d=dict(inverse=err,log=logerr,gradient=graderr)
    if s.startswith('74_'):
        # Centered differences of signed psi in bohr, Richardson extrapolation.
        evaluator=jax.jit(apply)
        def lap(h):
            Y=np.vstack([z*L+h*np.eye(2*n),z*L-h*np.eye(2*n)])
            rel=[]
            for a in np.array_split(Y,len(Y)//8):
                ss,ll=evaluator(params,a)
                rel.extend(np.array(ss*s1[0]*j.exp(ll-l1[0])))
            return -np.sum(np.array(rel)-1)/(2*n*h*h)
        t=(4*lap(.045)-lap(.09))/3
        v=data[0,1]+energy(y,L)[0]-energy(x,L)[0]
        point=np.load(root/f'point_{s}.npy')[0,0,1]
        d['finite_diff_error']=float(abs(point-(t+v)*1.e6))
        print(d,flush=True)
        assert d['finite_diff_error']<.02
    (root/f'verify_{s}.json').write_text(json.dumps(d,indent=2))
if __name__=='__main__':
    for s in sys.argv[1:]:verify(s)
