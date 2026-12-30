"""Cost model only. No correction, chain or score is inferred from this measurement."""
import json,time,ctypes as ct
import numpy as np
from qrec_verify import guided
from sample import load
import os
n=108
z,i,j,g,h=load(n)
edges=np.column_stack([i,j]).astype(np.int32)
engine=guided.load_engine()
host=ct.CDLL('./host.so')
assert host.qmbl_init(b'state108.dat')==0
ptr=ct.c_void_p
host.logpsi.argtypes=[ptr,ct.c_int,ct.c_int,ptr,ptr]
host.logpsi.restype=None
x=np.load('train108.npz')['xs'].reshape(-1,n)[:4096].copy()
rng=np.random.default_rng(375036)
beta=np.tile(np.geomspace(.05,1.,16),256)
a,b=np.empty(len(x)),np.empty(len(x))
cpu=time.process_time()
start=time.monotonic()
for k in range(3):
    for mode in (0,-1):
        seeds=rng.bit_generator.random_raw(len(x))
        y,st=guided.propose(engine,edges,z['f'],x,beta,seeds,mode)
        host.logpsi(y.ctypes.data,len(y),n,a.ctypes.data,b.ctypes.data)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        if mode==0:
            y1,s1=guided.propose(engine,edges,z['f'],x[:1],beta[:1],seeds[:1],1)
            assert np.array_equal(y[:1],y1) and abs(st[0,0]-s1[0,0])<1e-8
dt=time.process_time()-cpu
record=dict(cpu=dt,wall=time.monotonic()-start,threads=int(os.environ['OMP_NUM_THREADS']),
            sweeps=3,paths=4096,guide_cpu_per_sweep=dt/3,
            guide_hours_at_four_cores=dt/3*4096/3600/4)
print(record)
json.dump(record,open('bench108.json','w'),indent=2)
