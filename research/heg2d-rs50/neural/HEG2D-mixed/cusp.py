# SPDX-License-Identifier: Apache-2.0
"""Linear distortion of a pair separation at exact coincidence."""
from data import *
from generate import fields
from safety import validate
from candidate40 import build


def check(x,idx,steps):
    y=x.copy()
    y[:,idx]=y[:,0]
    n=y.shape[1]
    tangent=np.zeros((len(x),2*n,2))
    tangent[:,:2]=np.eye(2)*.5
    tangent[:,2*idx:2*idx+2]=-np.eye(2)*.5
    for _ in range(steps):
        D,H=fields(y,np.zeros((len(x),2*n)),n/26)[2:4]
        tangent=(np.eye(2*n)+H/8)@tangent
        y+=D.reshape(y.shape)/8
    np.testing.assert_allclose(y[:,idx],y[:,0],atol=1e-12)
    mat=tangent[:,:2]-tangent[:,2*idx:2*idx+2]
    sv=np.linalg.svd(np.linalg.inv(mat),compute_uv=False)
    return [sv.min(),np.median(sv),sv.max()]


if __name__=='__main__':
    validate(targets[0],reciprocal(40),build)
    result={}
    for k in targets:
        n,r,s=dims(k)
        x=np.load('draws/'+k+'.npz')['rows'][:,0,2:2+2*n].copy().reshape(-1,n,2)
        result[k]={'parallel':check(x,1,8)}
        if not s:result[k]['opposite']=check(x,n//2,8)
    x=np.load('archive/third.npz')['probes'][:,0].copy()
    result['cap50']={'parallel':check(x,1,16),'opposite':check(x,13,16)}
    print(result)
    save('cusp.json',result)
