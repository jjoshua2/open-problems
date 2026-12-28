"""Dense JAX vs recorded factors and independent LAPACK signed determinants."""
import json
import sys

import jax
import numpy as np
import state


def compare(path,params):
    z=np.load(path)
    info=json.loads(str(z['info']))
    assert info['scale']==.8 and info['quadratic']==.64
    spins=z['xs'].reshape(-1,196)
    q=z['o'].reshape(-1,5)
    up=np.where(spins>0)[1].reshape(len(spins),98)
    dn=np.where(spins<0)[1].reshape(len(spins),98)
    ref=[]
    est=[]
    jax.config.update('jax_enable_x64',True)
    fun=jax.jit(state.build(dict(n_sites=196,instance_id="J1J2/square_196_P_0.6")))
    for k in range(0,len(spins),64):
        u=up[k:k+64]
        d=dn[k:k+64]
        sign,log=np.linalg.slogdet(params['f'][u[:,:,None],d[:,None,:]])
        f=q[k:k+64,3]
        odd=((sign*f<0)+u.sum(axis=1))%2
        ref.append(log+np.log(abs(f))+1j*np.pi*odd)
        est.append(np.asarray(fun(params,spins[k:k+64])))
    y=np.concatenate(ref)
    diff=np.concatenate(est)-y
    assert np.isfinite(diff).all()
    err=abs(diff.real)
    phase=abs(np.angle(np.exp(1j*diff.imag)))
    ids=np.unique(np.r_[np.arange(0,len(spins),192),err.argmax(),phase.argmax(),
                        q[:,4].argmin(),q[:,4].argmax(),q[:,1].argmax(),abs(q[:,3]).argmin()])
    np.savez_compressed(f'ref-{info["seed"]}.npz',x=spins[ids],logpsi=y[ids])
    return dict(n=len(spins),max_abs_dlog_abs=err.max(),max_abs_dphase=phase.max(),
                p999=np.quantile(err,.999),above_tolerance=int(((err>=1e-6)|(phase>=1e-6)).sum()),
                worst_chain_draw=[int(err.argmax()//info['steps']),int(err.argmax()%info['steps']+1)])


if __name__=='__main__':
    params=dict(np.load(sys.argv[1]))
    print(json.dumps({p:compare(p,params) for p in sys.argv[2:]},allow_nan=False,indent=2))
