# SPDX-License-Identifier: Apache-2.0
"""Fit amplitude controls on old mixtures only. Fresh samples are reserved."""
from tensor_order import *
from replay_triads import pair
def read(name,s):
    with np.load(root/f'{name}{s}.npz') as z:return tuple(z[k] for k in 'lFeHQ')
def parameters():
    choices={}
    for name,sub in [('path',dict(original=[0],final=[8],average=list(range(8)),untied=list(range(9)),laplacian=[9],square=[10],cumulant=[9,10],together=list(range(11)))),
                     ('star',dict(oblique=[0,1,2,3,4,5],square=[6,7,8],triad=[0],peaks=[1,2,3,6],selection=[4,5,7,8],all=list(range(9))))]:
        zs=[read(name,s) for s in seeds[:2]]
        choices[name]={}
        for k,idx in sub.items():
            if k=='average':
                L=np.zeros((11,1));L[:8,0]=1/8
                proj=[(l,F@L,e,H@L,L.T@(Q@L)) for l,F,e,H,Q in zs]
                a=L@fit(proj,[0],.01)
            else:a=fit(zs,idx,.01)
            d=[pair(eval_at(a,z),eval_at(a*0,z)) for z in zs]
            print(name,k,np.round(np.array(d)[:,0],3),np.round(a,5),flush=True)
            choices[name][k]=a.tolist()
    choices['tensor']={k:a.tolist() for k,a in np.load(root/'params.npz').items()}
    (root/'fit.json').write_text(json.dumps(choices,indent=2))
if __name__=='__main__':parameters()
