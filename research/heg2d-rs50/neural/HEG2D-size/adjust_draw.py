# SPDX-License-Identifier: Apache-2.0
"""Separate sampling from feature fitting and validation. Never replace a failed sample."""
from adjust_plan import *
import cell_eval
def params(tri,r,guide=False):
    if not guide or tri:return cell26.params(tri,r,guide)
    p=list(cell26.params(False,r,False))
    p[6]=p[6]+np.sqrt(r/50)*(cell26.params(False,50,'fresh')[6]-cell26.params(False,50,False)[6])
    return tuple(p)
def sample(name):
    tri,r,seed=draws[name]
    data,rates=cell26.draw(params(tri,r,True),seed)
    assert np.isfinite(data).all() and rates[:,0].min()>0
    print(name,rates.mean(0),flush=True)
    np.savez_compressed(root/(name+'.npz'),data=data,rates=rates,seed=seed,tri=tri,r=r)
def evaluate(name):
    old=cell_eval.root,cell_eval.params
    cell_eval.root,cell_eval.params=root,params
    try:cell_eval.evaluate(name)
    finally:cell_eval.root,cell_eval.params=old
def baseline(name):
    tri,r,rows,sh,*_=spec(name)
    z=rows.reshape(-1,106)
    x,u=cb.positions(z,26)
    v=cb.vector(r,16,'old')
    out=[]
    for i in range(0,len(x),32):
        a,b=cb.group(x[i:i+32],u[i:i+32],z[i:i+32,0],sh.ravel()[i:i+32],tri,r,[16])
        Z,l,h=b[0]
        out.append(cb.cost(Z,a,l,h,v))
    np.savez_compressed(root/(name+'_arms.npz'),**{'16_old':np.vstack(out).reshape(24,80,2)})
if __name__=='__main__':
    for key in sys.argv[1:]:
        for fn in [sample,evaluate,baseline,build]:
            fn(key)
            jax.clear_caches()
