# SPDX-License-Identifier: Apache-2.0
"""Draw the predeclared samples. Use one process per case (Numba globals)."""
from forecast import targets,np,Path
import sys,time,hashlib
from sample import draw,N,RS,state,from_patunz,logpsi

start=time.process_time()
key=sys.argv[1]
seed=913000+100*(targets+["26_P_21_5_15"]).index(key)+(10000 if '--repeat' in sys.argv else 0)
par=from_patunz(np.load(state))
assert par[2][-1]==0.
np.testing.assert_allclose(-2*(par[0][:,1]-3*par[0][:,0])/(RS*np.sqrt(N*np.pi)),[1/3,1])
x=np.random.default_rng(seed+77).random((24,N,2))
x[1::2]=.5+.14*(x[1::2]-.5)
rows,rates=draw(seed,x,*par,80)
assert np.isfinite(rows).all()
folder=Path('repeat' if '--repeat' in sys.argv else 'draws')
folder.mkdir(exist_ok=True)
np.savez_compressed(folder/(key+'.npz'),rows=rows,rates=rates,seed=seed,
                    sha=hashlib.sha256(state.read_bytes()).hexdigest())
print(key,seed,rates.mean(0),time.process_time()-start,flush=True)
