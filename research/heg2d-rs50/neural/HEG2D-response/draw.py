# SPDX-License-Identifier: Apache-2.0
"""Neural amplitude intervention on identical fractional nodes."""
from sample26 import params, draw, wave, src, L
from pathlib import Path
from math import comb
import numpy as np
import time, hashlib
densities=(30,40,50)
def rescale(rs):
    u,c,p,w,bb,a,bc,coeff=params()
    rho=rs/50
    scale=np.sqrt(rho)
    u*=scale
    cusp=np.array([1/3,1.])
    # u(t)=(t-1)^3 poly(t) and t=2r/L. Add gamma*(rho-sqrt(rho))*L50*t*(1-t)^8/2.
    for i in range(6):
        u[:,i+1]-=cusp*(rho-scale)*L/2*(-1)**i*comb(5,i)
    np.testing.assert_allclose(2*(3*u[:,0]-u[:,1])/(L*rho),cusp,atol=1.e-10)
    return u,c,p*scale,w,bb,a*scale,bc,coeff
if __name__=='__main__':
    start=time.process_time()
    Path('draws').mkdir(exist_ok=True)
    for rs in densities:
        seed=2301710+rs*100
        y,rates=draw(rescale(rs),seed,.5,24,120,2600,24)
        assert np.isfinite(y).all()
        np.savez(f'draws/n{rs}.npz',y=y,rates=rates,seed=seed,sha=hashlib.sha256(src.read_bytes()).hexdigest())
        print(rs,rates.mean(0),y[:,:,54].max(),time.process_time()-start,flush=True)
