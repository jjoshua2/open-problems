# SPDX-License-Identifier: Apache-2.0
"""Use the same sampler at two densities with a single compilation per size."""
import sys,time,hashlib,json
from pathlib import Path
import numpy as np
start=time.process_time()
first=sys.argv[1]
assert first.endswith('_20') and Path('models',first,'params.npz').is_file()
from sample import draw,N,RS
import heg2d_sjb as heg
assert RS==20
L20=heg.L
Path('draws').mkdir(exist_ok=True)
for rs in (20,10):
    label=first[:-2]+str(rs)
    state=Path('models',label,'params.npz')
    # Compile the sampler in a reference box. Positions and log gradients are fractional.
    # Transform only the coefficient conversion, kinetic and potential prefactors.
    heg.L=L20*rs/20
    u,c,p=heg.from_patunz(np.load(state))
    heg.check_cusp(u)
    heg.L=L20
    seed=8200000+100*N+rs
    initial=np.random.default_rng(seed+77).random((32,N,2))
    rows,rates=draw(seed,initial,u,c,p,80)
    fac=20/rs
    kin=rows[:,:,0]-1e6*rows[:,:,1]
    rows[:,:,1]*=fac
    rows[:,:,0]=kin*fac**2+1e6*rows[:,:,1]
    assert np.isfinite(rows).all()
    np.savez('draws/'+label+'.npz',rows=rows,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
    print(label,'cumulative CPU seconds including compile',round(time.process_time()-start,2),flush=True)
