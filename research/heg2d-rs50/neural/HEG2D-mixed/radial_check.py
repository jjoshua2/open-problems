# SPDX-License-Identifier: Apache-2.0
"""Independent output-space check and diagnostics on the selected 21/40 correction."""
from radial_fix import radial
from candidate40 import build,build_radial
from data import *
from generate import fields,mul,dot
import jax
jax.config.update('jax_enable_x64',True)


def check(folder):
    k=targets[0]
    y0=np.load(folder+'/'+k+'_arms.npz')['y'][8]
    raw=np.load(folder+'/'+k+'.npz')['rows']
    L=40*np.sqrt(21*np.pi)
    width=2*np.sqrt(40)
    p=dict(np.load('models/'+k+'/params.npz'))
    inst=json.loads(Path('instances',k+'.json').read_text())
    full,base=build_radial(inst),build(inst)
    from generate import features
    def single(raw,test):
        x=raw[:,2:44].copy().reshape(-1,21,2)
        u=raw[:,44:].copy()
        a,b=radial(x,L,21,width)
        g=features(x,L,40)[1][:,:,ids]@reciprocal(40)
        r=u+g-b
        v=u.copy()
        z=x.copy()
        for _ in range(8):
            d,H=fields(z,v,21/26)[2:4]
            J=np.eye(42)+H/8
            r=mul(np.linalg.inv(J),r)
            v=mul(J,v)
            z+=d.reshape(z.shape)/8
        c,t=radial(z,L,21,width)
        grad=r+t
        if test:
            def f(q):return full(p,q[None]*L)[1][0]
            np.testing.assert_allclose(jax.jit(jax.grad(f))(z[0].ravel()),grad[0],atol=1e-7)
            perm=z[:3].copy()
            perm[:,[0,1]]=perm[:,[1,0]]
            y=np.vstack([z[:3],perm,(z[:3]+.147)%1]).reshape(-1,42)*L
            sg,val=jax.jit(full)(p,y)
            ref,old=base(p,y[:3])
            np.testing.assert_array_equal(sg,np.r_[ref,-ref,ref])
            np.testing.assert_allclose(val.reshape(3,-1)-old,np.tile(c[:3]-a[:3],(3,1)),atol=1e-9)
        return np.column_stack([c-a,dot(grad,grad)-2*dot(v,t)+2*dot(u,b)])
    flat=raw.reshape(-1,86)
    # Reconstruct the reference gradient norm by the same inverse transport.
    def norm(a):
        x=a[:,2:44].copy().reshape(-1,21,2)
        u=a[:,44:].copy()
        r=u+features(x,L,40)[1][:,:,ids]@reciprocal(40)
        for _ in range(8):
            d,H=fields(x,u,21/26)[2:4]
            r=mul(np.linalg.inv(np.eye(42)+H/8),r)
            x+=d.reshape(x.shape)/8
        return dot(r,r)
    d=np.vstack([single(flat[j:j+32],j==0 and folder=='repeat') for j in range(0,len(flat),32)])
    d[:,1]-=np.concatenate([norm(flat[j:j+32]) for j in range(0,len(flat),32)])
    y=y0+(d*np.array([2,1e6/(42*L**2)])).reshape(y0.shape)
    a,b=stats(y),stats(y0)
    value=gain(a,b)
    file='radial_repeat.json' if folder=='repeat' else 'radial_fix.json'
    o=json.loads(Path(file).read_text())
    np.testing.assert_allclose(value,(o if folder=='repeat' else o[k])['2.0']['saving'],atol=1e-7)
    return dict(gain=value,rhat=rhat(a[1]-b[1]),loo=[min(b[2]-a[2]),max(b[2]-a[2])],
                splits=[gain(stats(y[sl]),stats(y0[sl])) for sl in [np.s_[::2],np.s_[1::2],np.s_[:,:40],np.s_[:,40:]]])


if __name__=='__main__':
    save('radial_check.json',{f:check(f) for f in ['draws','repeat']})
