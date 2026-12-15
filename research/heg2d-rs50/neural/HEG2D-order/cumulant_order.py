# SPDX-License-Identifier: Apache-2.0
"""Amplitude response transported through all existing maps without altering the nodes."""
from push_order import *
from peaks_order import seeds
import time
div=CDLL(str((folder/'div.so').resolve())).gradient
div.argtypes=[c_int,c_void_p,c_void_p]
div.restype=None
K=384*np.pi**2
def divergence(x):
    x=np.ascontiguousarray(x)
    grad=np.zeros((len(x),52))
    div(len(x),x.ctypes.data,grad.ctypes.data)
    return grad
def path(x):
    v=np.zeros((len(x),52))
    p=np.array(config('compressed')['p'])/3
    F=np.zeros((len(x),11));G=np.zeros((len(x),52,11))
    for i in range(9):
        U,g,h,_=kernel(x,v,2.)
        F[:,i]=U;G[:,:,i]=K*g
        if i<8:
            F[:,9]+=np.trace(h,axis1=1,axis2=2)/8
            G[:,:,9]+=divergence(x)/8
            F[:,10]+=K*(g*g).sum(1)/8
            G[:,:,10]+=2*K*(h@g[...,None])[:,:,0]/8
            x=x+1.5*g.reshape(x.shape)
            G=np.linalg.solve(np.eye(52)+1.5*h,G)
    for j in range(3):
        r,H,_=stepkernel(x,v,p)
        G=np.linalg.solve(np.eye(52)+H,G)
        x=x+r.reshape(x.shape)
    return x,F,G.transpose(0,2,1)
def calc(t):
    s,i=t
    src=here if s in seeds else folder
    x=np.load(src/f'base{s}.npz')['x'][i:i+1200]
    z=np.load(folder/f'phys{s}.npz')
    y,u,v=[z[k][i:i+1200] for k in ['x','u','v']]
    X,F,G=map(np.concatenate,zip(*(path(x[k:k+80]) for k in range(0,len(x),80))))
    np.testing.assert_allclose(X,y,rtol=0,atol=1e-11)
    return F,2e6/DEN*(G@(u-v)[:,:,None])[:,:,0],1e6/DEN*(G@G.transpose(0,2,1))
def run(ids):
    with ProcessPoolExecutor(5) as pool:
        for s in ids:
            while not (folder/f'phys{s}.npz').exists():time.sleep(2)
            F,H,Q=map(np.concatenate,zip(*pool.map(calc,[(s,i) for i in range(0,9600,1200)])))
            z=np.load(folder/f'phys{s}.npz')
            np.savez(folder/f'path{s}.npz',F=F,H=H,Q=Q,e=z['e'],l=z['log'])
            print(s,flush=True)
if __name__=='__main__':run(seeds[:2]+[644931,644932,645051,645052])
