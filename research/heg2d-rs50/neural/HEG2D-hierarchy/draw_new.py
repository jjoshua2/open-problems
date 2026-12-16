# SPDX-License-Identifier: Apache-2.0
"""Short independent chains at fixed r_s, using the deposited SJB checkpoints."""
import sys,time,hashlib
from pathlib import Path
import numpy as np
start=time.process_time()
label=sys.argv[1]
assert Path('models',label,'params.npz').is_file()
from sample import draw,from_patunz,state,N,RS
assert RS==30
seed=7600000+100*N+int(RS)
u,c,p=from_patunz(np.load(state))
initial=np.random.default_rng(seed+77).random((32,N,2))
rows,rates=draw(seed,initial,u,c,p,80)
assert np.isfinite(rows).all()
Path('draws').mkdir(exist_ok=True)
np.savez('draws/'+label+'.npz',rows=rows,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
print(label,'CPU seconds including compile',round(time.process_time()-start,2),flush=True)
