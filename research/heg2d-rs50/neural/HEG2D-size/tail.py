# SPDX-License-Identifier: Apache-2.0
"""Explore removing the artificial jump where the Fourier completion ends."""
from fix_spin import *
from size_eval import delta_fn
import carrier
from base import aggregate
def spin_models(k):
    p=construct(k)
    H=p['cutoff']
    n,r,_,L=box(k)
    j=np.r_[0,2:9]
    # Full correction takes the charge average, restoring the parallel slope.
    delta=.5*(p['u_anti']-p['u_par']) * H**(j+3)-H/3*poly.coef[j]
    d=np.insert(delta,1,3*delta[0])
    a,w=leggauss(96)
    x=(a+1)/2
    h=(H/r)**2*j0(np.outer(wave(n),H*x/r))@(w*(x-1)**3*x*np.polynomial.polynomial.polyval(x,d))
    pp=p['p']
    options={'ref':(0,pp),'quarter':(.25,pp-.5*h/n),'half':(.5,pp-h/n),
             'charge':(1,pp-2*h/n),'further':(1.5,pp-3*h/n)}
    for q in [1.,1.5,2.,2.5]:
        options['taper'+str(q)]=(0,pp+2*h/n*(1-np.exp(-(wave(n)/q)**4)))
    return d,options

def shifts(k):
    p=construct(k)
    H=p['cutoff']
    n,r,_,L=box(k)
    d,opts=spin_models(k)
    df=delta_fn({j:b for j,(a,b) in opts.items()},p['p'])
    coeff=np.array([a for a,b in opts.values()])
    def calc(x,key,tag=None):
        assert key==k
        i,j=np.triu_indices(n,1)
        v=x[:,i]-x[:,j]
        v-=np.rint(v)
        R=np.linalg.norm(v,axis=2)
        t=np.minimum(R*L/H,1)
        a=np.polynomial.polynomial.polyval(t,d)
        b=np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyder(d))
        f=((t-1)**3*a).sum(1)
        g=(3*(t-1)**2*a+(t-1)**3*b)*L/H/np.maximum(R,1e-25)
        G=aggregate(n,i,j,v*g[:,:,None])
        u,w=df(x,key)
        return u+f[:,None]*coeff,w+G[:,:,None]*coeff
    return calc

def run_tail(k):
    raw=np.load('charge/'+k+'.npz')['rows']
    f=raw.reshape(-1,raw.shape[-1])
    orig=carrier.deltas
    try:
        carrier.deltas=shifts(k)
        z=np.vstack([carrier.batch2(k,f[i:i+32]) for i in range(0,len(f),32)])
    finally:
        carrier.deltas=orig
    opts=spin_models(k)[1]
    z=z.reshape(*raw.shape[:2],3,len(opts),2)
    from size_eval import control_stats
    np.savez_compressed('charge/'+k+'_tail.npz',z=z)
    return control_stats(k,z,opts,'charge')
if __name__=='__main__':save('tail.json',{k:run_tail(k) for k in experiments[:2]})
