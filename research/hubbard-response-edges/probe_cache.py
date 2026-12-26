"""Regression test for repeated calls on one row with a recycled Fast object address."""
import numpy as np
from sampler import State,load
for ly,seed in [(16,1619),(32,1613)]:
    d=np.load(f'{ly}_{seed}_fresh.npz')
    x=d['X'][0,:6];e=d['x'][0,:6,0,2]
    s=State(load(ly))
    r=np.stack([s.val(y) for y in x])
    b=s.val(x)
    print(ly,'singleton',abs(r[:,2]-e),'batch',abs(b[:,2]-e),'log',abs(r[:,0]-b[:,0]).max(),flush=True)
    np.testing.assert_allclose(r,b,rtol=0.,atol=1.e-9)
    np.testing.assert_allclose(b[:,2],e,rtol=0.,atol=1.e-9)
