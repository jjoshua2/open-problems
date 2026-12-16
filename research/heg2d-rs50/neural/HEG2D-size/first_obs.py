# SPDX-License-Identifier: Apache-2.0
from first_core import *
@njit(cache=True)
def obs(x,par):
    u,c,p,w,bb,a,bc,k=par
    t,_,g,o=nb.kinetic_with_grad(x,u,c,p,bc)
    h,lap,d=nn.corr_derivs(x,w,bb,a)
    _,v,tr=capped(field(x,c,k),4.)
    h+=v
    e=t+b.potential(x)/(26*L)-(lap+tr+2*g@h+h@h)/(52*L*L)
    q=np.zeros(8)
    for i in range(len(nb.G)):
        phase=x@nb.G[i]
        q[nb.SH[i]]+=np.cos(phase).sum()**2+np.sin(phase).sum()**2-26.
    return e,np.concatenate((o,d,q)),g+h
@njit(cache=True,parallel=True)
def batch(x,par):
    e=np.zeros(len(x))
    o=np.empty((len(x),958))
    g=np.empty((len(x),52))
    for i in prange(len(x)):
        e[i],o[i],g[i]=obs(x[i],par)
    return e,o,g
if __name__=='__main__':
    a=np.load('adjust/new50_eval.npz')['rows'].reshape(-1,106)
    x=points()
    p=initial('warm')
    e,o,g=batch(x,p)
    print(abs(e*1e6-a[:,0]).max(),abs(g-a[:,54:]).max(),o.shape,flush=True)
    assert np.max(abs(e*1e6-a[:,0]))<1e-6 and abs(g-a[:,54:]).max()<1e-7
