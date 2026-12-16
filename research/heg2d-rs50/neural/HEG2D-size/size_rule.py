# SPDX-License-Identifier: Apache-2.0
"""Continue a short radial state and complete its long waves in a larger periodic cell."""
from base import *
from scipy.special import j0
from numpy.polynomial.legendre import leggauss
from state_capped import _closed_shell
from scipy.interpolate import PchipInterpolator
tangent=Path('../HEG2D-tangent')
cells=['37_P_37_0_30','42_P_21_21_30']
def source(k):
    return '21_P_21_0_30' if box(k)[2]==box(k)[0] else '26_P_13_13_30'
def load_source(k):
    return dict(np.load(tangent/'models'/(source(k)+'_close')/'params.npz'))
shells=np.array([1,2,4,5,8,9,10,13])
def wave(n):
    return np.sqrt(4*np.pi*shells/n)

def hankel(k,q):
    p=load_source(k)
    n,r,up,L=box(source(k))
    h=L/2
    a,w=leggauss(96)
    x=(a+1)/2
    def radial(name,gamma):
        v=p[name]
        c=np.insert(v,1,(3*h*h*v[0]-gamma)/h**3)
        return (h*(x-1))**3*np.polynomial.polynomial.polyval(h*x,c)
    u=radial('u_par',1/3)
    if up<n:u=.5*(u+radial('u_anti',1.))
    return (h/r)**2*(j0(np.outer(q,h*x/r))@(w*x*u))
def ideal(k):
    n,r,up,L=box(k)
    v=np.array([next((i,j) for i in range(5) for j in range(5) if i*i+j*j==s) for s in shells])
    overlap=np.zeros(len(v))
    for count in [up,n-up]:
        if count:
            g=_closed_shell(count,2*np.pi)
            occ=set(map(tuple,np.vstack([g,-g,[0.,0.]]).astype(int)))
            overlap+=np.array([sum((a+i,b+j) in occ for a,b in occ) for i,j in v])
    return 1-overlap/n
def rpa_charge(k):
    n,r,_,_=box(k)
    s=1/ideal(k)
    return -.5*(np.sqrt(s*s+8*r/wave(n)**3)-s)

def candidates(k):
    n,r,up,L=box(k)
    src=source(k)
    ns=box(src)[0]
    q0,q=wave(ns),wave(n)
    orig=np.pad(load_source(k)['p'],(0,4))
    u0,u=hankel(k,q0),hankel(k,q)
    ref=rpa_charge(k)
    ratio=(u0+ns*orig/2)/rpa_charge(src)
    def complete(y):return 2*(ref*y-u)/n
    # Only add missing modes through the eighth shell, hold the ratio below q0[0].
    frozen=np.interp(q,q0,ratio)
    plasmon=np.interp(q,np.r_[0,q0],np.r_[1.,ratio])
    return dict(continued=complete(frozen),plasmon=complete(plasmon),
                copy=orig,radial=np.zeros(8),rpa=complete(1.),
                volume=orig*ns/n,curved=complete(PchipInterpolator(q0,ratio)(np.maximum(q,q0[0]))))

def checkpoint(k):
    p=load_source(k)
    p['p']=candidates(k)['continued']
    p['cutoff']=np.array(box(source(k))[3]/2)
    return p

def make(keys):
    for k in keys:
        n,r,up,L=box(k)
        assert r==30 and box(source(k))[0]<=n
        assert up in (n,n//2) and 2*up>=n
        p=checkpoint(k)
        assert p['cutoff']<=L/2
        folder=Path('models')/k
        folder.mkdir(parents=True,exist_ok=True)
        np.savez(folder/'params.npz',**p)
        Path('instances').mkdir(exist_ok=True)
        save('instances/'+k+'.json',dict(instance_id='HEG2D/square_'+k,model='HEG2D',
            lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))
        print(k,p['p'])
if __name__=='__main__':
    for k in cells:np.testing.assert_allclose(candidates(source(k))['continued'][:4],load_source(k)['p'])
    make(cells)
