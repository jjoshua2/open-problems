# SPDX-License-Identifier: Apache-2.0
"""Prospective balanced 26-electron source and density repeat."""
import sys
from refine_model import *
root=Path('refine26')
def cell(r):return f'26_P_13_13_{r}'
def state(r):return root/(cell(r)+'_model.npz')
def trial(r):
    k=cell(r)
    inst,p,_=wf.trial(k)
    half=box(k)[3]/2
    assert abs(p['cutoff']-half)<=np.spacing(half)
    p['cutoff']=np.asarray(half)
    return inst,p
def models(r):
    v=np.zeros(32)
    h=v.copy()
    v[15:17]=.25
    h[18:21]=[-.25,-.25,-.125]
    t=np.sqrt(r/30)
    b=v+h
    return dict(flat=np.zeros(32),angular=t*b,vector=t*v,shear=t*h,constant=b,
                linear=t*t*b,half=.5*t*b,reverse=t*(v-h))
def setup():
    for r in [30,50]:
        inst,p=trial(r)
        path=Path('instances',cell(r)+'.json')
        if path.exists():assert json.loads(path.read_text())==inst
        else:save(path,inst)
        np.savez(state(r),**p)
    save(root/'directions.json',{r:models(r) for r in (30,50)})
def draw(r):
    import holdout
    holdout.rare40=cell(r)
    holdout.long_run()
    holdout.sample(cell(r),1781000+100*[30,50].index(r),str(root),state(r))
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    else:draw(int(sys.argv[1]))
