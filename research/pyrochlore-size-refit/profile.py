"""Separate the costs on the physical pyrochlore hosts."""
import json,time,ctypes as ct
import numpy as np
from qrec_verify import guided
from sample import load
import sys
engine=guided.load_engine()
host=ct.CDLL('./host.so')
ptr=ct.c_void_p
host.logpsi.argtypes=[ptr,ct.c_int,ct.c_int,ptr,ptr]
host.logpsi.restype=None
out={}
for n in [96,108]:
    z,i,j,g,h=load(n)
    edges=np.column_stack([i,j]).astype(np.int32)
    assert host.qmbl_init(f'state{n}.dat'.encode())==0
    x=np.load(f'train{n}.npz')['xs'].reshape(-1,n)[:1024].copy()
    rng=np.random.default_rng(375036)
    beta=np.tile(np.geomspace(.05,1.,16),64)
    a,b=np.empty(len(x)),np.empty(len(x))
    out[n]=[]
    for mode in (0,-1):
        seeds=rng.bit_generator.random_raw(len(x))
        start=time.process_time()
        y,st=guided.propose(engine,edges,z['f'],x,beta,seeds,mode)
        cost=time.process_time()-start
        start=time.process_time()
        host.logpsi(y.ctypes.data,len(y),n,a.ctypes.data,b.ctypes.data)
        dt=time.process_time()-start
        info=dict(guide=cost,host=dt,means=st.mean(0).tolist(),peak=st.max(0).tolist())
        print(n,mode,info,flush=True)
        out[n].append(info)
json.dump(out,open(sys.argv[1],'w'),indent=1)
