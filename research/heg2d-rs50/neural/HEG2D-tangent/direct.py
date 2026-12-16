# SPDX-License-Identifier: Apache-2.0
"""Independent sampling of a transferred state. One process per cell."""
from transfer import new,raw_data
import numpy as np,sys,time,hashlib
from pathlib import Path
start=time.process_time()
k=sys.argv[1]
assert k in new
from sample import draw,N,RS,state,from_patunz
par=from_patunz(np.load(state))
assert par[2][-1]==0.
np.testing.assert_allclose(2*(3*par[0][:,0]-par[0][:,1])/(RS*np.sqrt(N*np.pi)),[1/3,1.])
seed=1602100+new.index(k)*100
x=np.random.default_rng(seed+77).random((24,N,2))
x[1::2]=.5+.14*(x[1::2]-.5)
raw,rates=draw(seed,x,*par,80)
assert np.isfinite(raw).all()
Path('draws').mkdir(exist_ok=True)
np.savez_compressed('draws/'+k+'.npz',rows=raw,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
print(k,seed,rates.mean(0),time.process_time()-start,flush=True)
