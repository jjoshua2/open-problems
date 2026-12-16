# SPDX-License-Identifier: Apache-2.0
"""Test a conditional radial force projection and a density-channel projection."""
from spin_matrix import *
from scipy.special import j1
def transforms(k,p,q,m=128):
    n,r,u,L=box(k)
    H=float(p['cutoff'])
    S,g,i,err=liquid.solve(k,p,m,False)
    assert err<1e-8
    z=np.linspace(0,H/r,2001)
    R=np.linalg.norm(np.fft.fftfreq(m)[np.indices((m,m))],axis=0)*L/r
    def grad(key,sl):
        a=np.polynomial.Polynomial(np.insert(p['u_'+key],1,(3*H**2*p['u_'+key][0]-sl)/H**3))
        return r*(a*np.polynomial.Polynomial([-H,1])**3).deriv()(z*r)
    f=(grad('par',1/3)-grad('anti',1))/2
    from scipy.ndimage import map_coordinates
    th=np.arange(32)*np.pi/64
    pts=np.array([np.cos(th),np.sin(th)])[:,:,None]*z[None,None,:]*(m*r/L)
    a=map_coordinates(g,pts,mode='grid-wrap',order=3).mean(0)
    b=-2*j1(q[:,None]*z)*z*f/q[:,None]
    return np.array([np.trapezoid(b*h,z,axis=1) for h in [1,a,a*a,np.sqrt(np.maximum(a,0))]])
if __name__=='__main__':
    k=cells['equal']
    q=sr.wave(26)
    print(transforms(k,params(),q))
    print(model('high')['charge']/(12/13)**2)

def closures(name,m=128):
    k=cells[name]
    n,r,u,L=box(k)
    p=params()
    q,O=modes(k,24)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    full=P+Q*(1+(-.75+4*h)/(1+16*h*h))
    w=1e6/n*(q/r)**2
    y=model(name)
    a=transforms(cells['equal'],p,sr.wave(n),m)
    z=(2*u/n-1)**2
    np.testing.assert_allclose(z*a[0],y['spin'],atol=1e-8)
    def price(x):
        b=np.zeros_like(q)
        for t,c in zip(sr.wave(n),x):b[np.isclose(q,t)]=c
        return cm.harmonic(S,h,full,b)@w
    return {j:price(z*v-y['charge']) for j,v in zip(['plain','hole','two','root'],a)}|{'base':price(np.zeros(8))}
