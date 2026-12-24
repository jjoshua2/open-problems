import numpy as np, ctypes as ct, sys
sys.path.insert(0,'.')
from ewald import *
lib=ct.CDLL('/workspace/hubbard/heg/physics5/codex_winding_98e6197/native_work/gas.so')
lib.sample.restype=None
lib.sample.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_void_p]+[ct.c_int]*5+[ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_void_p]
z=np.load('../heg-periodic-fields/modes/cycle-14_30.npz')
p=np.concatenate([z[k] for k in ('base',)] )
print(p.shape)
pp=np.zeros(80); pp[:36]=p
rng=np.random.default_rng(3)
x=np.ascontiguousarray(rng.uniform(0,L,(6,42)))
out=np.empty((6,6+42))
lib.sample(3,14,7,30.,pp.ctypes.data,0,6,0,0,0,0.,x.ctypes.data,out.ctypes.data,None,None)
for i in range(6):
    print(out[i,4], potential_rs(x[i]/RS), out[i,5])
