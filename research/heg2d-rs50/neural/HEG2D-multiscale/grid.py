# SPDX-License-Identifier: Apache-2.0
import numpy as np
from ctypes import CDLL,c_int,c_void_p
from pathlib import Path
from move import G,w,L,N,potential
from scipy.special import erf,erfc
def make():
    t=np.arange(-3,133)/256
    x,y=np.meshgrid(t,t,indexing='ij')
    r=np.hypot(x,y)
    f=-erf(3.5*r)/np.where(r==0,1,r)
    f[r==0]=-7/np.sqrt(np.pi)
    for a in range(-2,3):
        for b in range(-2,3):
            if a or b:
                r=np.hypot(x+a,y+b)
                f+=erfc(3.5*r)/r
    for (a,b),v in zip(G,w):f+=2*v*np.cos(a*x+b*y)
    return np.ascontiguousarray(f)
table=make()
fn=CDLL(str(Path('response2/grid.so').resolve())).grid_energy
fn.argtypes=[c_int]+[c_void_p]*3
fn.restype=None
def energy(x):
    x=np.ascontiguousarray(x,dtype=float)
    assert x.shape==(len(x),26,2)
    e=np.zeros(len(x))
    fn(len(x),table.ctypes.data,x.ctypes.data,e.ctypes.data)
    return (e+N*w.sum())/(N*L)
if __name__=='__main__':
    rng=np.random.default_rng(151)
    x=rng.random((1024,26,2))
    x[:128,1,:]=x[:128,0,:]+rng.uniform(.485,.515,(128,2))
    e=potential(x)
    print(abs(e-energy(x)).max())
    np.testing.assert_allclose(e,energy(x),atol=1e-13,rtol=0)
