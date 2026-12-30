"""Check the optional contraction against the saved fit on fresh and archived rows."""
from pilot import *
import sys
n=int(sys.argv[1])
rng=np.random.default_rng(71907+n)
arch=np.load(f'{n}configs.npz')['x']
fresh=np.stack([rng.permutation(np.repeat([1,-1],n//2)) for _ in range(2048)])
x=np.ascontiguousarray(np.vstack([arch,fresh]),np.int8)
def ev(name,arm):
    host=C.CDLL('./'+name+'.so')
    host.qmbl_init.argtypes=[C.c_char_p]
    host.logpsi.restype=None
    host.logpsi.argtypes=[ptr,integer,integer,ptr,ptr]
    assert host.qmbl_init(f'host-{n}-{arm}.dat'.encode())==0
    re=np.empty(len(x)); im=np.empty(len(x))
    t=time.perf_counter(); c=time.process_time()
    host.logpsi(x.ctypes.data,len(x),n,re.ctypes.data,im.ctypes.data)
    dt=time.perf_counter()-t
    print('RATE',name,n,arm,len(x),(time.process_time()-c)/len(x),len(x)/dt,flush=True)
    return re+1j*im
for arm in (1,2):
    orig=ev('host',arm)
    faster=ev('fast',arm)
    error=abs(np.expm1(faster-orig))
    print('DELTA',n,arm,np.quantile(error,[.5,.99,1]),flush=True)
    assert max(error)<1e-7 and np.isfinite(error).all()
