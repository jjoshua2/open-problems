# SPDX-License-Identifier: Apache-2.0
"""Independent, longer direct estimates for the eight selected cases."""
from sample import label,from_patunz,np,state,draw,N,RS,hashlib
from cases import SELECTED
assert label in SELECTED or label=='114_P_57_57_30_near'
u,c,p=from_patunz(np.load(state))
seed=3500000+100*N+int(RS)+(700000 if label.endswith('_tune') else 0)
rows,rates=draw(seed,np.random.default_rng(seed+77).random((32,N,2)),u,c,p,640)
e=rows[:,:,0]
assert np.isfinite(e).all()
np.savez_compressed(f'metrics/confirm_{label}.npz',base=e,rates=rates,seed=seed,sha=hashlib.sha256(state.read_bytes()).hexdigest())
print(label,e.mean(),e.mean(1).std()/np.sqrt(31),flush=True)
