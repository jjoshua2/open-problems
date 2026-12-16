# SPDX-License-Identifier: Apache-2.0
"""Stress all four corners and amplitude controls. Test determinant symmetry and energy units."""
import jax
jax.config.update('jax_enable_x64',True)
from state import adapter
from stress import probe
from data import targets,dims,json,Path,np,save,spectral,reciprocal,fresh,solve,select
from check_units import check
from generate import fields,features
from geometry import ids
from state import wrap


def screen(k,folder='draws'):
    n,r,_=dims(k)
    L=r*np.sqrt(np.pi*n)
    inst=json.loads(Path('instances',k+'.json').read_text())
    p=dict(np.load(f'models/{k}/params.npz'))
    raw=np.load(Path(folder,k+'.npz'))['rows'][:8,0]
    x=raw[:,2:2+2*n].copy().reshape(-1,n,2)
    m=jax.jit(adapter(True).build(inst))
    def base(y):
        return {0:np.asarray(m(p,y.reshape(len(y),-1)*L)[1])}
    coef={str((d,b)):(spectral*b/d,d,0) for d in [.5,1.] for b in [.5,1.]}
    train=select(fresh(k,folder)[1][-1],slice(12))
    coef.update(reciprocal=(reciprocal(r),1.,0),response=(solve(train),1.,0),
                pair=(solve(train,True),1.,0),zero=(np.zeros(4),1.,0))
    out=probe(x,r,base,coef)
    c=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    b=base((.5+c[:,None,None,None]*(x[None]-.5)).reshape(-1,n,2))[0].reshape(len(c),-1)
    out['maxima']['start']=np.max((2*(b-b[:1])+2*n*np.log(c[:,None]))[1:])
    print(k,out,flush=True)
    return out


def validate(k,coef=spectral,build_candidate=None):
    n,r,_=dims(k)
    L=r*np.sqrt(n*np.pi)
    raw=np.load('draws/'+k+'.npz')['rows'][:4,0]
    Path('archive').mkdir(exist_ok=True)
    np.savez('archive/'+k+'.npz',point=raw)
    check(k)
    inst=json.loads(Path('instances',k+'.json').read_text())
    p=dict(np.load(f'models/{k}/params.npz'))
    base=adapter(True).build(inst)
    app=wrap(inst,base,coef) if build_candidate is None else build_candidate(inst)
    x=raw[:,2:2+2*n].copy().reshape(-1,n,2)
    u=raw[:,2+2*n:].copy()
    f,g=features(x,L,r)
    grad=u+g[:,:,ids]@coef
    sg,log=base(p,x.reshape(len(x),-1)*L)
    y=x.copy()
    for _ in range(8):
        D,H=fields(y,u,n/26)[2:4]
        grad=np.linalg.solve(np.eye(2*n)+H/8,grad[...,None])[...,0]
        y+=D.reshape(y.shape)/8
    ex=y.copy()
    ex[:,[0,1]]=ex[:,[1,0]]
    signs,a=jax.jit(app)(p,np.vstack([y,ex,(y+.296)%1]).reshape(-1,n*2)*L)
    np.testing.assert_array_equal(signs,np.r_[sg,-sg,sg])
    err=abs(a.reshape(3,-1)-log-f[:,ids]@coef).max()
    h=jax.jit(jax.grad(lambda z:app(p,z[None]*L)[1][0]))(y[0].ravel())
    delta=abs(h-grad[0]).max()
    print('log/grad',k,float(err),float(delta),flush=True)
    assert err<1e-8 and delta<1e-6
    jax.clear_caches()


if __name__=='__main__':
    save('stress.json',{k:screen(k) for k in targets})
    for k in targets:
        validate(k)
