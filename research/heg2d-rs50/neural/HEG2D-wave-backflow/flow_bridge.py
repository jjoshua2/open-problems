# SPDX-License-Identifier: Apache-2.0
"""Undo the triad amplitude change at the same sample points, using the previous integrated estimator."""
from prepare_flow import *
def bridge(s):
    a=np.load(raw(s))['a'].reshape(-1,106)
    def chunk(b):
        e0,lw,y,g=b[:,0],b[:,1],b[:,2:54].reshape(-1,N,2),b[:,54:]
        l,e,_=process(y,g,np.zeros(8),e0)
        return np.column_stack([l-lw,e])
    out=np.vstack([chunk(b) for b in np.array_split(a,100)]).reshape(24,400,2)
    if s in valseeds:
        np.testing.assert_allclose(out,np.load(f'direct/v{s}.npz')['joint'][:,:,:2],rtol=0,atol=1.e-6)
    np.savez_compressed(folder/f'bridge{s}.npz',joint=out)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:list(pool.map(bridge,valseeds+newseeds))
