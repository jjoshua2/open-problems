# SPDX-License-Identifier: Apache-2.0
"""Explore longer motions on the original cap draws. Use draws/repair_cap.npz from HEG2D-repair."""
import numpy as np
from pathlib import Path
from build_neural import local,expand,reduce
from draw import rescale
from sample26 import L
import time
if __name__=='__main__':
    r=np.load('../HEG2D-repair/cap.npz')
    raw=np.load('../HEG2D-repair/draws/repair_cap.npz')
    np.testing.assert_allclose(r['probes'],raw['y'][:,::60])
    ref=np.load('../HEG2D-repair/cap_motion.npz')['z']
    # Only directly sampled full-strength data. Fold the linear change into the parameters.
    start=time.process_time()
    x=raw['y'][:,:,:52].copy().reshape(-1,26,2)
    a=local(x,rescale(50),L)
    e=a[:,0]+.5*a[:,2]+.25*a[:,3]
    np.testing.assert_allclose(e.reshape(32,240),r['e']+r['f'][:,:,0,1:].sum(2),rtol=0.,atol=1.e-6)
    a[:,0]=e
    a[:,5:57]+=.5*a[:,57:]
    # No strength changes needed for this scan.
    a[:,1:5]=0.
    a[:,57:]=0.
    z=np.vstack([expand(x[i:i+32],50,L,a[i:i+32],False)[:,:,:20] for i in range(0,len(a),32)])
    z=z.reshape(32,240,4,20)
    np.testing.assert_allclose(z[:,:,:2],ref,rtol=0.,atol=1.e-6)
    for i in (2,3):
        np.savez_compressed(f'archive/cap_{i}.npz',z=z[:,:,i])
    print('extended',time.process_time()-start,flush=True)
