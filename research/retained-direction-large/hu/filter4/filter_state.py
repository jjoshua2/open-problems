"""Optional multiplicative corrections for the pinned 28+28 Hubbard parent.
After bootstrap, put this file, host_state.py, gradient.py, host.cpp, cbf.cpp,
prf.cpp and the exported parent plus filter NPZ in the same directory.
"""
import importlib.util
from pathlib import Path
import numpy as np

def module(name):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(name+'.py'))
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def build(params_path):
    host=module('host_state').build(params_path)
    with np.load(params_path,allow_pickle=False) as z:
        if (int(z['L']),int(z['N']))!=(64,56) or z['t2']!=0:raise ValueError('expected 8x8, 28+28, t2=0')
        np.testing.assert_array_equal(z['nn'].reshape(64,4),np.array([[8*(k//8)+(k+1)%8,8*(k//8)+(k-1)%8,(k+8)%64,(k-8)%64] for k in range(64)]))
        names=z['response_names'].tolist()
        c=z['response_coef']
        assert c.shape==(len(names)+1,)
    features=module('gradient').features
    def apply(x):
        x=np.asarray(x,np.int8).reshape(-1,128)
        s=x[:,64:]+2*x[:,:64]
        if np.all(c[2:]==0) and names[0]=='freeH':
            d=(s==3).reshape(-1,8,8)
            nbr=np.logical_or.reduce([np.roll(d,step,axis) for step in (-1,1) for axis in (1,2)])
            factor=c[0]+c[1]*((s==0)&~nbr.reshape(-1,64)).sum(1)
        else:
            f=features(s,np.ones(len(s)))
            factor=c[0]+np.stack([f[k] for k in names],axis=1)@c[1:]
        return host(x)+np.log(np.abs(factor))+1j*np.pi*(factor<0)
    apply.stats=host.stats
    return apply
