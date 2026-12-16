# SPDX-License-Identifier: Apache-2.0
"""Size-free profile prices and density derivatives by angular integration."""
from base import tau50,save
import numpy as np
from scipy.special import erfc,gamma
from scipy.integrate import quad

def integral(a,b,c):
    return quad(a,b,c,epsabs=2e-12,epsrel=2e-12,limit=160)[0]

def terms(r):
    t=tau50*(r/50)**1.5
    c=2*np.sqrt(t)/r
    # x=q^2/4. erfc(c q)^2 is the upper square Gaussian quadrant.
    def moment(d):
        s=7/4+d
        def value(theta):
            B=.5+(c/np.sin(theta))**2
            return 2/np.pi*gamma(s)*B**(-s)/4**d
        def response(theta):
            z=(c/np.sin(theta))**2
            return value(theta)*s/2*z/(.5+z)
        return np.array([integral(fun,0,np.pi/4) for fun in [value,response]])
    J=np.array([moment(i) for i in range(5)])
    m=J[:,0]/J[0,0]
    dm=(J[:,1]-m*J[0,1])/J[0,0]
    K=1.e6*((1+r/20)*t/r**2)**2/np.sqrt(8*r)*J[0,0]
    raw=dict(moments=m,derivative=dm,K=K)
    for tag,h in [('neutral',0.),('flat',1/3)]:
        mu=m[1]-h*m[2]
        slope=dm[1]-h*dm[2]
        var=m[2]-2*h*m[3]+h*h*m[4]-mu**2
        raw[tag]=dict(scalar=mu,log_slope=slope,gain=K*(var+(mu-1/3)**2),vs_scalar=K*var)
    return raw

def verify():
    out={}
    for r in [5,10,12,15,20,22,25,30,35,40,50,100,1000]:
        d=terms(r)
        c=2*np.sqrt(tau50*(r/50)**1.5)/r
        Q=np.array([integral(lambda q:q**2.5*(q*q/4)**i*np.exp(-q*q/2)*erfc(c*q)**2,0,24) for i in range(5)])
        eps=1.e-4
        fd=(terms(r*np.exp(eps))['moments']-terms(r*np.exp(-eps))['moments'])/(2*eps)
        d['quadrature_error']=abs(Q/Q[0]-d['moments']).max()
        d['derivative_error']=abs(d['derivative']-fd).max()
        assert d['quadrature_error']<1.e-9 and d['derivative_error']<1.e-7
        out[str(r)]=d
        print(r,*[np.round(list(d[k].values()),4) for k in ['neutral','flat']])
    return out
if __name__=='__main__':save('gaussian_moments.json',verify())
