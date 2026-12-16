# SPDX-License-Identifier: Apache-2.0
import numpy as np
from pathlib import Path
import ctypes as ct
import time,json
from concurrent.futures import ProcessPoolExecutor
root=Path('data')
groups=[['42_P_21_21_50','58_P_29_29_50','74_P_37_37_50'],
        ['21_P_21_0_75','37_P_37_0_40','37_P_37_0_75']]
order=[g[i] for i in range(3) for g in groups]
par=np.array([0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325])
pair=np.array([-1.1875422568607594,0.3532259180273676,0.49779092458922347,-0.2487840639887931,-1.0397898147253812,-0.9947287236442777])
square=-5382.305237705831
seedpar=np.r_[pair,1.]
def dims(s):
    N,rs=int(s.split('_')[0]),int(s.split('_')[4])
    return N,rs,np.sqrt(N*np.pi)*rs
def fields(x,v,scale,coeff=par):
    lib=ct.CDLL('./radial.so')
    fn=lib.fields
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_double]+[ct.c_void_p]*8
    fn.restype=None
    t,n,_=x.shape
    m=2*n
    assert x.flags.c_contiguous and v.flags.c_contiguous and v.shape==(t,m)
    assert x.dtype==v.dtype==np.float64
    arrays=[np.zeros((t,*shape)) for shape in [(6,),(m,6),(m,),(m,m),(m,m)]]
    fn(t,n,scale,*(a.ctypes.data for a in (coeff,x,v,*arrays)))
    return arrays
def features(f,b,g,H,scale,am):
    Q=scale*square*np.sum(g*g,1)
    R=2*scale*square*(H@g[...,None])
    return np.column_stack([f,Q])*am,np.concatenate([b,R],axis=2)*am
