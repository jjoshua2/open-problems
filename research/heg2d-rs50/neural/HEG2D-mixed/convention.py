# SPDX-License-Identifier: Apache-2.0
"""Move just the determinant by restoring the starting Jastrow at output coordinates."""
from data import *
from generate import fields,features,mul,dot
from state_capped import _g_shells,build
import jax
import jax.numpy as j
jax.config.update('jax_enable_x64',True)


def test(k):
    n,r,_=dims(k)
    L=r*np.sqrt(np.pi*n)
    a=1e6/(2*n*L**2)
    p=dict(np.load('models/'+k+'/params.npz'))
    inst=json.loads(Path('instances',k+'.json').read_text())
    N=inst['params']['N_up']
    i,h=np.triu_indices(n,1)
    same=(i<N)==(h<N)
    def coeff(v,g):
        return np.insert(v,1,(3*(L/2)**2*v[0]-g)/(L/2)**3)
    C=j.asarray(np.where(same[:,None],coeff(p['u_par'],1/3),coeff(p['u_anti'],1.)))
    def amp(x):
        d=x[i]-x[h]
        dist=L*j.linalg.norm(d-j.round(d),axis=1)
        val=j.polyval(C.T[::-1],dist)
        z=j.sum(j.minimum(0.,dist-L/2)**3*val)
        for u,G in zip(p['p'],_g_shells(1.,4)):
            t=x@G.T
            z+=u*.5*j.sum(j.cos(t).sum(0)**2+j.sin(t).sum(0)**2-n)
        return z
    calc=jax.jit(jax.vmap(jax.value_and_grad(amp)))
    def batch(raw,check=False):
        x=raw[:,2:2+2*n].copy().reshape(-1,n,2)
        u=raw[:,2+2*n:].copy()
        f,g=features(x,L,r)
        z=raw[:,0]*0
        y=x.copy()
        v=u.copy()
        grad=u+g[:,:,ids]@spectral
        ell=f[:,ids]@spectral
        for step in range(1,9):
            D,H=fields(y,v,n/26)[2:4]
            J=np.eye(2*n)+H/8
            z+=np.linalg.slogdet(J)[1]
            v=mul(J,v)
            y+=D.reshape(y.shape)/8
        fx,gx=map(np.asarray,calc(x))
        fy,gy=map(np.asarray,calc(y))
        if check:
            assert not any(jj in p for jj in ['w','ps'])
            # Remove the analytic Jastrow from the full function by taking a ratio at zero backflow.
            m=build(inst)
            pp=dict(p,eta_par=np.zeros(8),eta_anti=np.zeros(8))
            pos=x[:3].reshape(3,-1)*L
            z0=np.asarray(m(pp,pos)[1])
            from state_capped import _closed_shell
            l=0.
            for xx,count in [(x[:3,:N],N),(x[:3,N:],n-N)]:
                if count:
                    t=xx@_closed_shell(count,1.).T
                    l+=np.linalg.slogdet(np.concatenate([np.ones((*t.shape[:2],1)),np.cos(t),np.sin(t)],-1))[1]
            np.testing.assert_allclose(z0-l,fx[:3],atol=1e-9)
        # Shift gradient in output coordinates, subtract preimage cross term.
        R=np.stack([grad,gx.reshape(len(x),-1)],axis=2)
        y=x.copy()
        for _ in range(8):
            D,H=fields(y,u,n/26)[2:4]
            R=np.linalg.solve(np.eye(2*n)+H/8,R)
            y+=D.reshape(y.shape)/8
        G=gy.reshape(len(x),-1)
        delta=G-R[:,:,1]
        return np.column_stack([2*(fy-fx),a*(2*dot(R[:,:,0],delta)+dot(delta,delta)
                                  -2*(dot(v,G)-dot(u,gx.reshape(len(x),-1)))),z+2*ell])
    raw=np.load('draws/'+k+'.npz')['rows']
    flat=raw.reshape(-1,raw.shape[-1])
    data=np.vstack([batch(flat[i:i+32],i==0) for i in range(0,len(flat),32)]).reshape(*raw.shape[:2],3)
    base,rs,z=fresh(k)
    full=evaluate(rs[-1],spectral)
    np.testing.assert_allclose(full[:,:,0],data[:,:,2],atol=1e-9)
    t=stats(full+data[:,:,:2])
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    q=np.tile(raw[:4,0],(len(c),1))
    q[:,2:2+2*n]=.5+np.repeat(c,4)[:,None]*(q[:,2:2+2*n]-.5)
    b=build(inst)(p,q[:,2:2+2*n]*L)[1]
    ratio=(2*np.asarray(b)+batch(q)[:,[0,2]].sum(1)).reshape(len(c),-1)
    stress=np.max((ratio-ratio[:1]+2*n*np.log(c[:,None]))[1:])
    result=dict(vs_full=gain(t,stats(full)),vs_base=gain(t,stats(base)),ess=t[3],peak=t[5],stress=stress)
    print(k,result,flush=True)
    return result


if __name__=='__main__':
    save('convention.json',{k:test(k) for k in [targets[0],*targets[-2:]]})
