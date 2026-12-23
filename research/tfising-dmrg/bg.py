import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
import numpy as np,time,ctypes,glob
lib=None
g=glob.glob(sys.prefix+'/lib/libmkl_rt.so*')
if g: lib=ctypes.CDLL(g[0])
def mk(a,b):
    c=np.empty((a.shape[0],b.shape[1]),a.dtype);f=lib.cblas_sgemm if a.dtype==np.float32 else lib.cblas_dgemm
    r=ctypes.c_float if a.dtype==np.float32 else ctypes.c_double
    f(101,111,111,a.shape[0],b.shape[1],a.shape[1],r(1.),a.ctypes.data_as(ctypes.c_void_p),a.shape[1],b.ctypes.data_as(ctypes.c_void_p),b.shape[1],r(0.),c.ctypes.data_as(ctypes.c_void_p),c.shape[1]); return c
for n in(250,500):
  for dt in('f4','f8'):
    a=np.random.rand(n,n).astype(dt);b=np.random.rand(n,2*n).astype(dt)
    for name,f in(('np',np.matmul),)+((('mkl',mk),) if lib else ()):
        f(a,b);k=int(3e9/(4*n**3))+1;t=time.process_time()
        for _ in range(k):f(a,b)
        print(n,dt,name,round(k*4*n**3/(time.process_time()-t)/1e9,1),'GF per cpu-s')
