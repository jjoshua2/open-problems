# SPDX-License-Identifier: Apache-2.0
"""Capped neural input at a new rs with the compact cusp carrier."""
from arc_affine import *
from kernel35 import poly
from refine_cap_draw import params,draw,evaluate,hashlib,src
import math
test='26_P_13_13_36'
ratio=36/50
scale=np.sqrt(ratio)
length=prev.L*ratio
def coefficients(ratio=ratio):
    scale,length=np.sqrt(ratio),prev.L*ratio
    u,c,p,w,bb,a,bc,b=params()
    cusp=np.array([1/3,1.])[:,None]*prev.L/2
    u=u*scale+(ratio-scale)*cusp*poly.coef
    np.testing.assert_allclose((3*u[:,0]-u[:,1])*2/length,[1/3,1.],atol=1e-10)
    return u,c,p*scale,w,bb,a*scale,bc,b*scale
def native(ratio=ratio):
    u,c,p,w,bb,a,bc,b=coefficients(ratio)
    p[16]=b
    return dict(uc=u,ec=c,p=p,w=w,bb=bb,a=a,bc=bc)
def plan36():
    d=extended()
    d['proposal']=versions(26,36,long)['center']*2.25
    d['pred']={j:v for j,v in d['pred'].items() if int(j)<=28}
    for j,arms in d['pred'].items():
        for a in arms.values():a['b'][4:]*=scale
        arms['unchanged_pair']=dict(b=extrapolate(int(j)))
    return d
def sample():
    p=coefficients()
    p[2][:8]+=np.array(json.loads((root/'dense_lock.json').read_text())['proposal'])
    a,rates=draw(p,1781700,1.,24,80,4800,64)
    assert np.isfinite(a).all()
    def adjusted(par):
        v=evaluate(a.reshape(-1,55),par).reshape(24,80,106)
        v[:,:,0]=(v[:,:,0]-1e6*v[:,:,1])/ratio**2+1e6*v[:,:,1]/ratio
        v[:,:,1]/=ratio
        assert np.isfinite(v).all()
        return v
    np.savez_compressed(root/'dense.npz',rows=adjusted(coefficients()),rates=rates,seed=1781700,
                         sha=hashlib.sha256(src.read_bytes()).hexdigest(),log=a[:,:,53],proposal=adjusted(p)[:,:,0])
if __name__=='__main__':
    if sys.argv[1]=='lock':
        save(root/'dense_lock.json',plan36())
        np.savez(root/'dense_model.npz',**native())
    elif sys.argv[1]=='sample':sample()
    else:raw_bank('dense',[4,8,16,20,24,28],test)
