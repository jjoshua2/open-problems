# SPDX-License-Identifier: Apache-2.0
"""Analytic density derivative of the screened finite-shell model. Retrospective."""
import numpy as np
from gradient_rule import modes,cm
from base import box,save,tau50
from exchange_test import calculate
from replay import read
import wave_forecast as wf

def derive(k,r,kind):
    q,O=modes(k)
    n=box(k)[0]
    S,h,M,P,Q=cm.fields_q(q,r,O)
    v=1/S
    dv=4*r*S/q**3
    t=tau50*(r/50)**1.5
    a=2*np.sqrt(t)*q/r
    R=1+(-.75+4*h)/(1+16*h*h)-.25
    g={'screen':S,'ratio':S/O,'lead':0,'full':1}[kind]
    A=P+Q*(.25+g*R)
    j=(1+h/8)**-8
    z=j*j
    x,y=v-1-A,v-1-2*A
    den=(1+j*x)*(1+j*y)*(1+z*x)*(1+z*y)
    C=j*z*x*y-1
    F=1+v*v*C/den
    w=1e6/n*(q/r)**2*(z-j)/4
    I=w@(A*F)
    np.testing.assert_allclose(I,calculate(k,r)[kind][2],atol=1.e-9,rtol=0)
    def response(da,du):
        dx,dy=du-da,du-2*da
        dlog=sum(b*(dx/(1+b*x)+dy/(1+b*y)) for b in [j,z])
        dF=(2*v*du*C+v*v*(j*z*(x*dy+y*dx)-C*dlog))/den
        return -(w@(da*F+A*dF))/I
    width=-10*t/(3*r*q)*a*np.exp(-a*a)/(2*np.sqrt(np.pi))
    strain=-Q*R*g*S*dv if kind in ['screen','ratio'] else 0
    terms=dict(scale=2+response(.5*A,dv),width=response(width,0.),spectator=response(strain,0.))
    alpha=sum(terms.values())
    eps=.0001
    val=lambda u:calculate(k,r*np.exp(u))[kind][2]
    numerical=np.log(val(-eps)/val(eps))/(2*eps)
    assert abs(alpha-numerical)<1.e-7
    return dict(I=I,alpha=alpha,parts=terms,check=abs(alpha-numerical))

def study():
    out={}
    for name,k in wf.keys.items():
        r=box(k)[1]
        a=read('wave_results/'+name)['costs']['tangent']['alpha']
        d={j:derive(k,r,j) for j in ['screen','ratio','lead','full']}
        d['measured']=a
        out[name]=d
        print(name,d['screen'],d['ratio']['alpha'],a,flush=True)
    return out

if __name__=='__main__':save('wave_exponent.json',study())
