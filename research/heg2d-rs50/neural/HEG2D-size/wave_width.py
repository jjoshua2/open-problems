# SPDX-License-Identifier: Apache-2.0
"""Hold the collective erfc cutoff fixed in spacing units, leaving the state untouched."""
import numpy as np
from scipy.special import erfc
from gradient_rule import modes,cm
from base import box,save,tau50
from replay import read
import wave_forecast as wf

def price(k,r,anchor):
    # Geometric mean and equal-variance convolution, with crossover anchored at 20.
    if anchor=='geometric':anchor=np.sqrt(20*r)
    if anchor=='quadrature':anchor=(.5/np.sqrt(r)+.5/np.sqrt(20))**-2
    if anchor=='capped':anchor=max(r,20)
    if anchor=='blend':anchor=np.sqrt(r*max(r,20))
    q,O=modes(k)
    n=box(k)[0]
    S,h,M,P,Q=cm.fields_q(q,r,O)
    t=tau50*(r/50)**1.5
    c=2*np.sqrt(tau50*(anchor/50)**1.5)/anchor
    p=-10*t/(3*r*q)*erfc(c*q)
    f=1+(-.75+4*h)/(1+16*h*h)
    return (cm.harmonic(S,h,p+Q*(.25+S*(f-.25)),0)@(1e6/n*(q/r)**2))[2]

def study():
    rows=read('exchange_results')
    out={}
    for name,d in rows.items():
        k=d['k']
        r=box(k)[1]
        p=lambda t:price(k,r,t)
        np.testing.assert_allclose(d['pred']['screen'],p(r),atol=1.e-9,rtol=0)
        out[name]=dict(r=r,I=d['I'][0],variable=p(r),fixed20=p(20),fixed30=p(30),
                       geometric=p('geometric'),quadrature=p('quadrature'),
                       capped=p('capped'),blend=p('blend'),power=d['pred']['empirical'])
    slopes={}
    for name,k in wf.keys.items():
        r=box(k)[1]
        eps=.0001
        alpha=lambda a:np.log(price(k,r*np.exp(-eps),a)/price(k,r*np.exp(eps),a))/(2*eps)
        slopes[name]={str(j):alpha(j) for j in [20,30,'geometric','quadrature','capped','blend']}
        print(name,out['normalized/'+name],slopes[name])
    errors={}
    for a,b in [(10,15),(20,25),(30,40),(10,40)]:
        y=[v for v in out.values() if a<=v['r']<=b]
        s=dict(count=len(y))
        for m in ['variable','fixed20','fixed30','geometric','quadrature','capped','blend','power']:
            s[m]=np.mean([abs(d['I']-d[m]) for d in y])
        errors[f'{a}-{b}']=s
        print(a,b,s)
    return dict(rows=out,slopes=slopes,errors=errors)

if __name__=='__main__':save('wave_width.json',study())
