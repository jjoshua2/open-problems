# SPDX-License-Identifier: Apache-2.0
"""Test a charge-mode susceptibility and the first surviving spin-sensitive mixed term."""
import spin_modes as sm, spin_plan as sp
import numpy as np
from base import box,save,_g_shells
from replay import read
def theory(k):
    n,r,u,L=box(k)
    q=sp.sr.wave(n)
    S,h,M,P,Q=sp.cm.fields_q(q,r,sp.sr.ideal(k))
    A=P+Q*(1+(-.75+4*h)/(1+16*h*h))
    w=1e6/n*(q/r)**2*np.array([len(g)/2 for g in _g_shells(1.,8)])
    v=1/S
    def energy(b):
        return sp.cm.harmonic(S,h,A,b)*w
    def derivative(b):
        result=[]
        for d,a in [(4,.5),(8,.5),(4,1.),(8,1.)]:
            l=(1+h/8)**(-2*d)
            Z=1+l*(v-1-2*a*A-2*b)
            result.append(.5*l*((v/Z)**2-1))
        return sp.dp.mat@np.array(result)*w
    def centered(B):
        result=[]
        for d,a in [(4,.5),(8,.5),(4,1.),(8,1.)]:
            l=(1+h/8)**(-2*d)
            Z=1+l*(v-1-2*a*A)
            result.append(.5*l*B*(1-v**2/(Z**2-(l*B)**2)))
        return sp.dp.mat@np.array(result)*w
    b=np.linspace(-.25,.35,8)
    np.testing.assert_allclose(centered(b),energy(-b/2)-energy(b/2),rtol=0,atol=1e-9)
    h0=.0001
    assert np.max(abs((energy(h0)-energy(-h0))/(2*h0)-derivative(0)))<1e-5
    first=np.stack([-w*M*S,-w*A*S,-w*h*A*S*(1-3*S)])
    return dict(first=first,exact=derivative(0)[:3],H=h,A=A,S=S,w=w)
def analyze(name):
    a=sm.calculate(name)
    y=a['derivative'][-1,:3]
    th=theory(a['k'])
    d=th['exact']
    den=np.linalg.norm(y[:2])
    err=lambda x:np.linalg.norm(x-y,axis=1)/np.linalg.norm(y,axis=1)
    out=dict(measurement=a,model=th,first_error=err(th['first']),error=err(d),
             coupling_ratio=np.linalg.norm(y[2])/den,cancellation=np.linalg.norm(y[0]+y[1])/den,
             singular_values=np.linalg.svd(y,compute_uv=False))
    if name in ['middle','high','outer']:
        b=read('spin50_forecast')['correction'] if name=='outer' else read('spin_forecasts')[name]['correction']
        b=np.array(b)*box(a['k'])[0]
        out['projection']=dict(analytic=d@b,observed=y@b,first=th['first']@b)
    print(name,np.round(out['error'],3),np.round(out['singular_values'],2),np.round(d,2),out.get('projection'))
    return out
def report(names):
    out={n:analyze(n) for n in names}
    for n,ctrl in [('middle','equal'),('high','equal'),('outer','control')]:
        if n in names:
            y=out[n]['measurement']['derivative'][-1,:3]
            e=out[ctrl]['measurement']['derivative'][-1,:3]
            out[n]['matched_change']=np.linalg.norm(y-e,axis=1)/np.linalg.norm(e,axis=1)
    return out
if __name__=='__main__':
    import sys
    save('spin26/response.json',report(sys.argv[1:] or ['equal','middle','high','control','outer','polar']))
