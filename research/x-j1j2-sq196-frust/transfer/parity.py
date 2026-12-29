"""Dense FP64 amplitude and NetKet energy controls from the unmodified verifier."""
import sys,json
from pathlib import Path
import numpy as np
import jax
from qrec_verify.hamiltonians import spin_lattice,spin_model
from qrec_verify.instance import per_site_divisor
import geometry,transferred


def check(path):
    z=np.load(path)
    info=json.loads(str(z['info']))
    raw=np.load(info['state'])
    name=str(raw['name'])
    ident=geometry.instance(name)
    inst=json.loads(Path('instances',ident+'.json').read_text())
    l=spin_lattice(inst)
    _,H,_=spin_model(**{k:l[k] for k in ('n','nn','nnn','J1','J2')})
    n=l['n']
    K=np.zeros((n,n))
    for group,c in [('nn',l['J1']),('nnn',l['J2'])]:
        for i,j,_ in l[group]:
            K[i,j]+=c
            K[j,i]+=c
    np.testing.assert_array_equal(K,geometry.matrix(name))
    f=raw['f']
    t,m,_,s,w=raw['tw'][:5]
    p=dict(f=f,K=K,t=t*info['scale'],m=m,s=s*info['quadratic'],w=w)
    if name=='sq-14x14-0.6' and 'valid-' in path:
        from entry import state
        for key,a in np.load('entry/state.npz').items():
            np.testing.assert_array_equal(a,p[key])
    else:
        state=transferred
    fun=jax.jit(state.build(inst))
    def psi(xs):
        b=np.pad(xs, ((0,-len(xs)%64),(0,0)),mode='edge').reshape(-1,64,n)
        return np.concatenate([np.asarray(fun(p,x)) for x in b])[:len(xs)]
    q=z['o'].reshape(-1,6)
    xs=z['xs'].reshape(-1,n)
    e=q[:,4]/n
    controls=np.unique(np.r_[np.arange(0,len(q),max(1,len(q)//8)),e.argmin(),e.argmax(),
                             q[:,1].argmax(),abs(q[:,3]).argmin()])
    ids=np.unique(np.r_[controls,np.linspace(0,len(q)-1,256,dtype=int)])
    sample=xs[ids]
    up=np.where(sample>0)[1].reshape(len(ids),n//2)
    dn=np.where(sample<0)[1].reshape(len(ids),n//2)
    sign,log=np.linalg.slogdet(f[up[:,:,None],dn[:,None,:]])
    logpsi=log+np.log(abs(q[ids,3]))+1j*np.pi*((up.sum(axis=1)+(sign*q[ids,3]<0))%2)
    vals=psi(sample)
    delta=np.max(np.abs(vals-logpsi))
    errors=[]
    for i in controls:
        x=xs[i]
        y,h=H.get_conn(x)
        a=psi(np.concatenate([x[None],y]))
        val=h@np.exp(a[1:]-a[0])/per_site_divisor(inst)
        errors.append(float(abs(val-e[i])))
    prefix=Path(path).stem
    np.savez_compressed(f'checks/{prefix}.npz',x=sample,logpsi=logpsi)
    np.savez_compressed(f'checks/{prefix}-weights.npz',**p)
    return dict(instance=ident,logs=len(ids),max_log_error=delta,energies=len(errors),
                max_energy_error=max(errors),ids=controls.tolist(),errors=errors,
                passed=bool(delta<1.e-6 and np.all(np.array(errors)<1.e-6)))


if __name__=='__main__':
    jax.config.update('jax_enable_x64',True)
    Path('checks').mkdir(exist_ok=True)
    for path in sys.argv[1:]:
        r=check(path)
        print(path,r['max_log_error'],r['max_energy_error'],r['passed'],flush=True)
        Path('checks',Path(path).stem+'.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
        assert r['passed']
        jax.clear_caches()
