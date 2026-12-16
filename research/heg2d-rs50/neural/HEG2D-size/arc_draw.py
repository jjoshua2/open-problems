# SPDX-License-Identifier: Apache-2.0
"""Use the analytic guide with unchanged local sampling schedule."""
from refine_cap_draw import *
from pathlib import Path
import json,sys
def draw_case(name,seed):
    par=params()
    par[2][:8]+=np.array(json.loads(Path('arc',name+'_lock.json').read_text())['proposal'])
    a,rates=draw(par,seed,1.,24,80,4800,64)
    assert np.isfinite(a).all()
    raw=a.reshape(-1,55)
    z=evaluate(raw,params()).reshape(24,80,106)
    proposal=evaluate(raw,par).reshape(24,80,106)
    assert np.isfinite(z).all() and np.isfinite(proposal).all()
    np.savez_compressed(Path('arc',name+'.npz'),rows=z,rates=rates,seed=seed,
                        sha=hashlib.sha256(src.read_bytes()).hexdigest(),log=a[:,:,53],proposal=proposal[:,:,0])
    print(name,seed,rates.mean(0),flush=True)
if __name__=='__main__':draw_case(sys.argv[1],int(sys.argv[2]))
