# SPDX-License-Identifier: Apache-2.0
"""Direct independent chains. One process per system."""
import os,sys,time,hashlib
from size_rule import *

def sample(k,seed,dest='draws',state=None):
    start=time.process_time()
    os.environ['HEG_INSTANCE']='instances/'+k+'.json'
    import _sampler as core
    assert core.N==box(k)[0] and core.RS==box(k)[1]
    if state is None:state=Path('models',k,'params.npz')
    p=dict(np.load(state))
    v=core.from_patunz(p)
    ratio=core.L/(2*float(p['cutoff']))
    assert ratio>=1 and v[-1][16]==0.
    np.testing.assert_allclose((3*v[0][:,0]-v[0][:,1])/p['cutoff'],[1/3,1.])
    x=np.random.default_rng(seed+77).random((24,core.N,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    raw,rates=core.draw(seed,x,*v,80,ratio)
    assert np.isfinite(raw).all()
    Path(dest).mkdir(exist_ok=True)
    np.savez_compressed(Path(dest,k+'.npz'),rows=raw,rates=rates,seed=seed,
                        sha=hashlib.sha256(state.read_bytes()).hexdigest())
    print(k,seed,rates.mean(0),raw[:,:,0].mean(),time.process_time()-start,flush=True)
if __name__=='__main__':
    k=sys.argv[1]
    sample(k,1760100+cells.index(k)*100)
