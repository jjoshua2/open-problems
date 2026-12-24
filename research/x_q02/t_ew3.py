import numpy as np, sys, dataclasses
sys.path.insert(0,'.'); sys.path.insert(0,'/workspace/hubbard/verifier')
from ewald import *
from qrec_verify.continuum import Ewald
Lb=RS*L
E=Ewald.build(np.eye(3)*Lb)
ef=E.energy_fn(14)
rng=np.random.default_rng(3)
for s in range(4):
    x=rng.uniform(0,Lb,(42,))
    print(float(ef(x)), potential_hartree(x))
import ctypes as ct
lib=ct.CDLL('/workspace/hubbard/heg/physics5/codex_winding_98e6197/native_work/gas.so')
lib.sample.restype=None
lib.sample.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_void_p]+[ct.c_int]*5+[ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_void_p]
z=np.load('../heg-periodic-fields/modes/cycle-14_30.npz'); pp=np.zeros(80); pp[:36]=z['base']
rng=np.random.default_rng(3)
xs=np.ascontiguousarray(np.stack([rng.uniform(0,Lb,(42,)) for s in range(4)]))
out=np.empty((4,48))
lib.sample(3,14,7,30.,pp.ctypes.data,0,4,0,0,0,0.,xs.ctypes.data,out.ctypes.data,None,None)
for i in range(4): print('gas',out[i,4]/RS, float(ef(xs[i])), potential_hartree(xs[i]), out[i,5])
