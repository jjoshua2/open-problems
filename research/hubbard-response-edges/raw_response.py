"""Extract the scalar full-to-bare amplitude ratio on parents and sampled edges."""
import time,ctypes as ct
import numpy as np
import sampler
from edges import hop
sampler.lib=ct.CDLL('./response_part.so')
sampler.lib.amplitudes.restype=None

def run(ly,seeds):
    z=np.load('runs.npz')
    st=sampler.State(sampler.load(ly))
    t=time.time()
    data={}
    for seed in seeds:
        k=f'{ly}_{seed}_'
        X=z[k+'x_X']
        rows=z[k+'edge_rows']
        y,m=hop(X[rows,np.arange(X.shape[1])],st.d['nn'],seed+10000)
        assert np.array_equal(m,z[k+'edge_m'])
        n=8 if ly==16 else 1
        a=np.stack([st.shift(np.concatenate([X,y]),b,False) for b in range(n)],axis=2)
        ref=np.concatenate([z[k+'o'][...,:n,:],z[k+'edge_o']])
        assert abs(a[...,:2]-ref[...,:2]).max()<1.e-6
        data[k+'cx']=a[:len(X),:,:,2]
        data[k+'cy']=a[len(X):,:,:,2]
        print(ly,seed,'C',np.percentile(data[k+'cx'][...,0],[0,1,25,50,75,99,100]),time.time()-t,flush=True)
        np.savez_compressed(f'ratio{ly}',**data)

if __name__=='__main__':
    for ly in (32,16):run(ly,[701,735,791])
