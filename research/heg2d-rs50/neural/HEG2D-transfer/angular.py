# SPDX-License-Identifier: Apache-2.0
from common import *
def moments(x):
    lib=ct.CDLL('./harmonics.so')
    fn=lib.harmonics
    fn.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*3
    fn.restype=None
    t,n,_=x.shape
    assert x.flags.c_contiguous and x.dtype==np.float64
    f,b=np.zeros((t,21)),np.zeros((t,n*2,21))
    fn(t,n,x.ctypes.data,f.ctypes.data,b.ctypes.data)
    return f,b
def allfeatures(x,rs):
    t,n,_=x.shape
    f,b,g,H,_=fields(x,np.zeros((t,2*n)),n/26)
    F,B=features(f,b,g,H,n/26,1.)
    P,Q=moments(x)
    a=np.sqrt(rs/50)
    return np.column_stack([F,P])*a,np.concatenate([B,Q],axis=2)*a
def task(arg):
    s,x,e=arg
    n,rs,L=dims(s)
    F,B=allfeatures(x,rs)
    return dict(local=packed(np.zeros(len(e)),e,F,B,np.zeros_like(F),2*n*L**2))
if __name__=='__main__':
    start=time.time()
    with ProcessPoolExecutor(4) as pool:
        for s in order:
            x,u,e,w=raw(s)
            args=[(s,x[i:i+64].copy(),e[i:i+64]) for i in range(0,len(x),64)]
            save('phi',s,list(pool.map(task,args)))
            print(s,time.time()-start,flush=True)
