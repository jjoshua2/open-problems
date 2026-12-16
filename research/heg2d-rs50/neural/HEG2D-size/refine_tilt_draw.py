# SPDX-License-Identifier: Apache-2.0
"""Direct local proposals under the locked charge tilt, plus original energy and score."""
from refine_cap_draw import *
import json
from pathlib import Path
def shifted():
    par=params()
    par[2][:8]+=np.array(json.loads(Path('refine26/proposal.json').read_text())['co'])
    return par
if __name__=='__main__':
    par=shifted()
    a,rates=draw(par,1781400,1.,24,80,4800,64)
    assert np.isfinite(a).all()
    raw=a.reshape(-1,55)
    z=evaluate(raw,params()).reshape(24,80,106)
    proposal=evaluate(raw,par).reshape(24,80,106)
    assert np.isfinite(z).all() and np.isfinite(proposal).all()
    np.savez_compressed('refine26/tilt.npz',rows=z,rates=rates,seed=1781400,
                        sha=hashlib.sha256(src.read_bytes()).hexdigest(),log=a[:,:,53],proposal=proposal[:,:,0])
