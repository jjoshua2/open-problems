# SPDX-License-Identifier: Apache-2.0
"""Compressed fits, independent spin control, and a refreshed response after one charge layer."""
from path_multi import *
from radial_multi import radial
from shape_multi import shape,basis
from design_multi import solve,moments
from replay_triads import pair
import sys
def radial_models():
    z=moments()
    return dict(simple=shape(z,1,4,.0025),rounded=basis(z,1,4)@np.array([-2.,.25]),
                smooth=shape(z,4,4,.0025),mixed=shape(z,4,4,.005,2),
                one=radial(z,1,4,'moment'),refreshed=solve(moments('next'),17,.01,'moment'))
def chunk(row):
    out=[]
    for k,t in pars.items():
        r=advance(row,base) if k=='refreshed' else row
        out.append(np.stack(paths(r,t,3,[3]),axis=1))
    return np.stack(out,1)
def part(arg):
    s,i=arg
    z=block(data(s),slice(i,i+1200))
    return parts(z,lambda r:(chunk(r),),96)[0]
def score(seeds):
    with ProcessPoolExecutor(6) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            out=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(out).all()
            d={k:out[:,i].reshape(24,400,2) for i,k in enumerate(pars)}
            np.savez_compressed(root/f'confirm{s}.npz',**d)
            if (root/f'scores{s}.npz').exists():
                v=np.load(root/f'scores{s}.npz')['previous']
                print(s,{k:np.round(pair(a,v),3).tolist() for k,a in d.items()},flush=True)
if __name__=='__main__':
    pars=radial_models()
    np.savez(root/'radial.npz',**pars)
    score(dict(all=new+archive,extra=confirm,prior=first+last+archive)[sys.argv[1]])
