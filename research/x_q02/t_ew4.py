import numpy as np, sys, ctypes as ct
sys.path.insert(0,'/workspace/hubbard/verifier')
from qrec_verify.continuum import Ewald
L=(14*4*np.pi/3)**(1/3.); Lb=30*L
E=Ewald.build(np.eye(3)*Lb); ef=E.energy_fn(14)
lib=ct.CDLL('/workspace/hubbard/heg/physics5/codex_winding_98e6197/native_work/gas.so')
lib.sample.restype=None
lib.sample.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_void_p]+[ct.c_int]*5+[ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_void_p]
z=np.load('../heg-periodic-fields/modes/cycle-14_30.npz'); pp=np.zeros(80); pp[:36]=z['base']
rng=np.random.default_rng(3)
xb=np.ascontiguousarray(np.stack([rng.uniform(0,Lb,(42,)) for s in range(3)]))
for name,xx in (('bohr',xb),('rs',xb/30)):
    out=np.empty((3,48))
    lib.sample(3,14,7,30.,pp.ctypes.data,0,3,0,0,0,0.,np.ascontiguousarray(xx).ctypes.data,out.ctypes.data,None,None)
    for i in range(3): print(name,out[i,4], out[i,4]/30, float(ef(xb[i])), out[i,0])
