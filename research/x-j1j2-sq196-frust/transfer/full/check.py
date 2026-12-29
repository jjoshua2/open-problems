"""Check the actual stateless library against the frozen JAX state including
random configurations, batch reordering, and difficult host inverses."""
import hashlib, json, time
from pathlib import Path
import numpy as np
import jax
from qrec_verify.external import _c_host
import transferred

jax.config.update('jax_enable_x64',True)

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def one(n,cell):
    key=f'../checks/c-{cell}-70219'
    weights=dict(np.load(key+'-weights.npz'))
    inst=json.loads(Path(f'../instances/Heisenberg/{cell}_P.json').read_text())
    jfunc=jax.jit(transferred.build(inst))
    host,*_=_c_host('host.so',f'{n}/state.dat')
    rng=np.random.default_rng(2281438881)
    samples=np.concatenate([np.load(f'../checks/c-{cell}-{s}.npz')['x'] for s in (70219,80341)])
    random=np.where(rng.normal(size=(8192,n)).argsort(axis=1)<n//2,1,-1).astype(np.int8)
    # Select the bottom 64 by smallest singular value, plus fixed random draws.
    def severity(x):
        u=np.where(x>0)[1].reshape(len(x),-1)
        d=np.where(x<0)[1].reshape(len(x),-1)
        mat=weights['f'][u[:,:,None],d[:,None,:]]
        return np.linalg.svd(mat,compute_uv=False)[:,-1]
    sig=np.concatenate([severity(part) for part in np.array_split(random,32)])
    hard=random[sig.argsort()[:64]]
    blocks={}
    for group,x in [('production_controls',samples),('random',random[:512]),('smallest_singular',hard)]:
        x=np.ascontiguousarray(x,dtype=np.int8)
        ref=np.asarray(jfunc(weights,x))
        got=host(x)
        assert np.isfinite(ref).all() and np.isfinite(got).all()
        perm=rng.permutation(len(x))
        y=np.concatenate([host(np.ascontiguousarray(x[ix])) for ix in np.array_split(perm,17)])
        np.testing.assert_array_equal(y,got[perm])
        err=abs(got-ref)
        blocks[group]=dict(n=len(x),max_log_delta=err.max(),phase_mismatches=int((abs(got.imag-ref.imag)>1e-9).sum()),
            max_relative_log=(err/np.maximum(1.,abs(ref.real))).max(),batch_order_exact=True)
    return dict(cell=cell,checkpoint=digest(key+'-weights.npz'),packed=digest(f'{n}/state.dat'),
                min_singular=sig.min(),groups=blocks)
if __name__=='__main__':
    out={'library_sha256':digest('host.so'),'source_sha256':digest('host.cpp'),
         'results':[one(64,'pyrochlore-2x2x4_64'),one(96,'shuriken_96')]}
    Path('parity.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for d in out['results']:
        print(d['cell'],[(k,v['max_log_delta']) for k,v in d['groups'].items()])
        for v in d['groups'].values():
            assert v['phase_mismatches']==0 and v['max_relative_log']<1e-6
