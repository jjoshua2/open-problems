# SPDX-License-Identifier: Apache-2.0
"""Factored continuum interaction with the analytic log derivative and checks."""
import collective as cm
import numpy as np
from scipy.integrate import simpson
from scipy.special import erfc
from base import tau50,save

def factor(r,dx=.002,limit=18):
    q=np.arange(dx,limit+dx/2,dx)
    S,h,M,P,Q=cm.fields_q(q,r,1.)
    v=1/S
    t=tau50*(r/50)**1.5
    a=2*np.sqrt(t)*q/r
    A=P+Q/4
    dA=A/2-10*t/(3*r*q)*a*np.exp(-a*a)/(2*np.sqrt(np.pi))
    dv=(v*v-1)/(2*v)
    j=(1+h/8)**-8
    k=j*j
    x,y=v-1-A,v-1-2*A
    dx0,dy0=dv-dA,dv-2*dA
    product=(1+j*x)*(1+j*y)*(1+k*x)*(1+k*y)
    dlogprod=sum(z*(dx0/(1+z*x)+dy0/(1+z*y)) for z in (j,k))
    R=j*k*x*y-1
    dR=j*k*(x*dy0+dx0*y)
    F=1+v*v*R/product
    dF=(2*v*dv*R+v*v*(dR-R*dlogprod))/product
    def integral(b):return simpson(1.e6/(16*r**2)*q**3*(k-j)*b,x=q)
    I=integral(A*F)
    width=-integral((dA-A/2)*F)/I
    response=-integral(A*dF)/I
    return dict(I=I,width=width,response=response,alpha=1.5+width+response)

def verify():
    out={}
    for r in [5,10,12,15,20,25,30,35,40,50,75,150,500]:
        u=cm.continuum(r)
        f=factor(r)
        np.testing.assert_allclose(f['I'],u['constant']['harmonic'][2],atol=1.e-8,rtol=1.e-10)
        dt=.0001
        numerical=np.log(factor(r*np.exp(-dt))['I']/factor(r*np.exp(dt))['I'])/(2*dt)
        dense=factor(r,.001,28)
        err=abs(dense['I']-f['I'])
        assert abs(numerical-f['alpha'])<1.e-7 and err<.0001
        out[str(r)]=dict(formula=f,grid_error=err,derivative_error=abs(numerical-f['alpha']),
                         empirical=150*(10/r)**(4/3),closures=u)
        print(r,np.round(list(f.values()),5),flush=True)
    return out
if __name__=='__main__':save('exponent.json',verify())
