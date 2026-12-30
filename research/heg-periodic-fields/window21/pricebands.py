# SPDX-License-Identifier: Apache-2.0
"""Price a fixed density ripple suggested by both starFine verifier cards.

Post-hoc diagnostic on two existing evaluation banks. No parameter fitting.
"""
import sys
import time
import resource
from types import SimpleNamespace
import numpy as np
from base21 import N, L, K, OUT, Path, sha, read, compact, ratio_rows, bank, enrich
from paths import average

CENTERS=np.arange(8,11)
DIRECTION=np.array([-.5,1.,-.5])
STEP=.003
# Use one representative per conjugate pair. Count all signs and both
# permutations. Each +/- pair has the same multiplicity here.
H=np.array([(i,j) for i in range(11) for j in range(-10,11)
            if (i,j)>(0,0) and 7.5**2 < i*i+j*j < 10.5**2])
W=np.maximum(0.,1.-2*abs(np.linalg.norm(H,axis=1)[:,None]-CENTERS))
W/=W.sum(0)
Q=H*(2*np.pi/L)

def bands(x):
    # Summing these two 1D waves avoids N times as many exponentials.
    z=np.exp(1j*(2*np.pi/L)*x[...,None]*np.arange(-10,11))
    p=z[:,:,0,10+H[:,0]]*z[:,:,1,10+H[:,1]]
    rho=p.sum(1)
    f=abs(rho)**2 @ W/N
    a=(p*rho[:,None,:].conj()).imag
    grad=(-2./N)*a@((W@DIRECTION)[:,None]*Q)
    return f,grad

def checks(index,x):
    sys.path.insert(0,str(Path(index,'verifier').resolve()))
    from qrec_verify import heg_bands
    c=SimpleNamespace(n=N,n_up=N,n_dn=0,dim=2,A=np.eye(2)*L,B=np.eye(2)*2*np.pi/L)
    probe=heg_bands.BandProbe(c)
    ref=probe.features(x)[:,[probe.names.index(f'charge_h{h}') for h in CENTERS]]
    f,g=bands(x)
    delta=abs(f-ref).max()
    assert delta<1.e-12
    np.testing.assert_allclose(g.sum(1),0.,atol=1.e-12)
    y=x.copy()
    h=1.e-5
    err=[]
    for j in range(N):
        for k in range(2):
            y[:,j,k]=x[:,j,k]+h
            u=bands(y)[0]
            y[:,j,k]=x[:,j,k]-h
            v=bands(y)[0]
            y[:,j,k]=x[:,j,k]
            err.append(abs((u-v)@DIRECTION/(2*h)-g[:,j,k]).max())
    assert max(err)<5.e-8
    return dict(probeHash=sha(Path(heg_bands.__file__)),maxValueError=delta,
                maxGradientError=max(err),step=h,points=len(x))

def run(index):
    tick=time.monotonic()
    out=OUT/'bandPrice.json'
    assert not out.exists()
    info=dict(step=STEP,centers=CENTERS,coefficients=DIRECTION,
              code=sha(Path(__file__)),unit='microhartree per electron',banks={})
    for i in (4,5):
        start=time.monotonic()
        key=f'starFinedraw{i}'
        x,y,d=bank(key)
        w,e=y[:,:,:2].transpose(2,0,1)
        if i==4:
            info['checks']=checks(index,x[:7,0])
        m,t=e.shape
        f=np.empty((m,t,3))
        cost=np.empty_like(e)
        for a in range(m):
            for j in range(0,t,128):
                s=slice(j,j+128)
                f[a,s],g=bands(x[a,s])
                cost[a,s]=K*np.einsum('bnd,bnd->b',g,g)
        u=f@DIRECTION
        mu=np.average(e,weights=w)
        def force(v):
            return ratio_rows(-2*(v-np.average(v,weights=w))*(e-mu),w)
        obj=dict(parent=ratio_rows(e,w),slope=force(u),gradient=ratio_rows(cost,w))
        for r,h in enumerate(CENTERS):
            obj[f'savingSlope{h}']=force(f[:,:,r])
        forms={k:{k:1} for k in obj}
        for name,mult in [('half',.5),('full',1.),('double',2.)]:
            a=STEP*mult
            v=w*np.exp(2*a*u)
            obj[name]=ratio_rows(e+a*a*cost,v)
            obj[name+'Price']=ratio_rows(a*a*cost,v)
            forms[name+'Price']={name+'Price':1}
            forms[name+'Gain']={'parent':1,name:-1}
        sec=time.monotonic()-start
        rec=enrich(obj,forms,d['seconds']+sec)
        rec.update(bank=d['bank'],seed=d['cfg']['seed'],rangeU=[u.min(),u.max()],seconds=sec)
        info['banks'][key]=rec
    info['mean']=average(list(info['banks'].values()))
    info.update(seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    for k,z in info['mean'].items():
        print(k,*z['value'])
    compact(out,info)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(sys.argv[1])
