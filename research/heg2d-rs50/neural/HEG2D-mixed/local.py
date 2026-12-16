# SPDX-License-Identifier: Apache-2.0
"""Independent mapped-base Laplacian, retaining the positive outer Dirichlet form."""
import jax
jax.config.update('jax_enable_x64',True)
from state_capped import build
from generate import fields,mul
from data import *
from imbalance import k as imbalance
import time


def mapped(raw,n,L,hess):
    x=raw[:,2:2+2*n].copy()
    u=raw[:,2+2*n:].copy()
    B=np.asarray(hess(x))+u[:,:,None]*u[:,None,:]
    scale=1e6/(2*n*L**2)
    np.testing.assert_allclose(-scale*np.trace(B,axis1=1,axis2=2),raw[:,0]-1e6*raw[:,1],atol=1e-3,rtol=1e-8)
    y=x.reshape(-1,n,2)
    path=[]
    out=[]
    eye=np.eye(2*n)
    for j in range(1,9):
        D,H=fields(y,u,n/26)[2:4]
        inv=np.linalg.inv(eye+H/8)
        u=mul(inv,u).copy()
        term=fields(y,u,n/26)[4]/8
        path.append((inv,term))
        y=y+D.reshape(y.shape)/8
        if j%4==0:
            metric=eye
            delta=0.
            for inv,term in reversed(path):
                metric=inv@metric@inv.transpose(0,2,1)
                delta+=np.einsum('nij,nij->n',metric,term)
            out.append(scale*(delta-np.einsum('nij,nij->n',metric-eye,B)))
    return np.column_stack(out)


def run_local(k,folder='draws'):
    n,r,_=dims(k)
    L=r*np.sqrt(np.pi*n)
    raw=np.load(folder+'/'+k+'.npz')['rows']
    model=build(json.loads(Path('instances',k+'.json').read_text()))
    params=dict(np.load('models/'+k+'/params.npz'))
    def log(x):return model(params,x[None]*L)[1][0]
    hess=jax.jit(jax.vmap(jax.hessian(log)))
    a=raw.reshape(-1,raw.shape[-1])
    kin=np.vstack([mapped(a[i:i+8],n,L,hess) for i in range(0,len(a),8)]).reshape(*raw.shape[:2],2)
    jax.clear_caches()
    np.savez_compressed(folder+'/'+k+'_kin.npz',kin=kin)


def compare(k,folder='draws'):
    base,R,z=fresh(k,folder)
    kin=np.load(folder+'/'+k+'_kin.npz')['kin']
    lrows=[(l,base[:,:,1]+z[:,:,i+2,2]+kin[:,:,i],F,0*M,K) for i,(l,e,F,M,K) in enumerate(R[2:])]
    a,b=corners(lrows),corners(R[2:])
    res=contrasts([tuple(u-v for u,v in zip(stats(x),stats(y))) for x,y in zip(a,b)])
    d=details(a)
    d['vs_old']={j:res[j] for j in keys}
    d['groups']=[contrasts([stats(x[sl]) for x in a]) for sl in
                 [np.s_[::2],np.s_[1::2],np.s_[:,:40],np.s_[:,40:]]]
    d['long_vs_start']=gain(stats(a[-1]),stats(base))
    print(k,np.round([d[j] for j in keys],2),d['vs_old'],flush=True)
    return d


if __name__=='__main__':
    out={}
    for k in [targets[2],targets[-1],targets[0],targets[1],targets[3],imbalance]:
        t=time.process_time()
        run_local(k)
        out[k]=compare(k)
        save('local.json',out)
        print('CPU',time.process_time()-t,flush=True)
