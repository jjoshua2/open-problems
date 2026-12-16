# SPDX-License-Identifier: Apache-2.0
"""One independent confirmation on the original square 26/50."""
from cell_joint import *
import refine_cap_draw as rd
def plan():
    out={}
    a,b=get('tri42',16,'old'),get('metric',16,'old')
    for tag,ix in {'radial':range(4,10),'reduced':[*range(4,10),*range(28,34)],'all':joint_sets['all']}.items():
        for label,v in [('tri',update(a,ix,.1)[0]),('square',update(b,ix,.1)[0]),('joint',joint(a,b,ix)['v'])]:
            out[label+'_'+tag]=v*np.sqrt(50/42)
    out['simple']=np.eye(40)[4]
    return dict(proposal=locked('fresh')['proposal'],changes=out)
def sample():
    p=rd.params()
    p[2][:8]+=np.array(json.loads((root/'hold_lock.json').read_text())['proposal'])
    data,rates=rd.draw(p,1790400,1.,24,80,4800,64)
    assert np.isfinite(data).all()
    raw=data.reshape(-1,55)
    rows=rd.evaluate(raw,rd.params()).reshape(24,80,106)
    prop=rd.evaluate(raw,p).reshape(24,80,106)[:,:,0]
    assert np.isfinite(rows).all() and np.isfinite(prop).all()
    np.savez_compressed(root/'hold.npz',rows=rows,proposal=prop,rates=rates,seed=1790400,log=data[:,:,53])
if __name__=='__main__':
    if sys.argv[1]=='lock':save(root/'hold_lock.json',plan())
    else:sample()
