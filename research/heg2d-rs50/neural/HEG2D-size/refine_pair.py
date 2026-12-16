# SPDX-License-Identifier: Apache-2.0
"""Freeze a six-Gaussian residual and independent chain target."""
from refine_search import *
def candidates():
    d=json.loads((root/'neural_search.json').read_text())
    v=np.array(d['scan']['pair']['0.001']['v'])
    s=np.zeros_like(v)
    s[11]=.05
    return dict(pair=v,mild=np.array(d['scan']['pair']['0.1']['v']),spin=s,both=v+s,
                compact=np.r_[1.,-.2,np.zeros(30)],double=2*v)
def draw():
    from refine_cap_draw import draw,params,evaluate,src
    par=params()
    ans,rates=draw(par,1781300,1.,24,80,4800,64)
    assert np.isfinite(ans).all()
    z=evaluate(ans.reshape(-1,55),par).reshape(24,80,106)
    assert np.isfinite(z).all()
    np.savez_compressed(root/'second.npz',rows=z,rates=rates,seed=1781300,
                        sha=hashlib.sha256(src.read_bytes()).hexdigest(),log=ans[:,:,53])
if __name__=='__main__':
    if sys.argv[1]=='lock':save(root/'pairs.json',candidates())
    else:draw()
