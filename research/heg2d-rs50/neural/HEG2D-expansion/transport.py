# SPDX-License-Identifier: Apache-2.0
from common import *
from scipy.special import erf,erfc
def table():
    p=np.arange(-3,133)/256
    x,y=np.meshgrid(p,p)
    r=np.hypot(x,y)
    f=-erf(3.5*r)/np.where(r==0,1,r)
    f[r==0]=-7/np.sqrt(np.pi)
    for i in range(-2,3):
        for j in range(-2,3):
            if i or j:
                d=np.hypot(x+i,y+j)
                f+=erfc(3.5*d)/d
    for i in range(8):
        for j in range(-7,8):
            if i or j>0:
                k=np.hypot(i,j)
                f+=2*erfc(np.pi*k/3.5)/k*np.cos(2*np.pi*(i*x+j*y))
    return np.ascontiguousarray(f)
tbl=table()
def energy(x,L):
    fn=ct.CDLL('./radial.so').grid_energy
    fn.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*3
    fn.restype=None
    e=np.empty(len(x))
    assert x.flags.c_contiguous
    fn(len(x),x.shape[1],tbl.ctypes.data,x.ctypes.data,e.ctypes.data)
    return e/(x.shape[1]*L)
