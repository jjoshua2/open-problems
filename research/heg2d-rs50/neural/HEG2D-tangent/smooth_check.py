# SPDX-License-Identifier: Apache-2.0
"""Unchanged off-support state, exchange and compression of the repaired trial."""
from true_cusp import *
import pressure

def check_one(k):
    n,r,up,L=box(k)
    inst=json.loads((old/'instances'/(k+'.json')).read_text())
    raw=raw_data(k)['rows'][:,0]
    x,u=positions(raw,n)
    p=params(k)
    same_fn=smooth_eta.build(inst)
    off=np.min(pair(x,L,up)[0],axis=1)>.08*r
    z=x[off].reshape(-1,n*2)*L
    s0,a0=jax.jit(adapter(True).build(inst))(p,z)
    sg,a=jax.jit(same_fn)(p,z)
    np.testing.assert_array_equal(s0,sg)
    np.testing.assert_allclose(a0,a,atol=1.e-8,rtol=0)
    b=x[:4].copy()*L
    b[:,1]=b[:,0]+np.array([.025,.01])*r
    swap=b.copy()
    swap[:,[0,1]]=swap[:,[1,0]]
    sign,val=jax.jit(build(inst))(p,np.vstack([b,swap,(b+.173*L)%L]).reshape(-1,2*n))
    np.testing.assert_array_equal(sign,np.r_[sign[:4],-sign[:4],sign[:4]])
    np.testing.assert_allclose(val.reshape(3,-1),np.tile(val[:4],(3,1)),atol=1e-8,rtol=0)
    return pressure.test_pressure(k)
if __name__=='__main__':
    pressure.build=smooth_eta.build
    save('smooth_pressure.json',{k:check_one(k) for k in [development[0],development[1],development[-1]]})
