# SPDX-License-Identifier: Apache-2.0
"""Secondary signed derivative and local nodal controls on every failed tail check."""
from pathlib import Path
import resource
import time
import numpy as np
import bridge
from sample import load,read,sha,compact,eq
from trial33 import Trial,OUT

def check(s,x):
    ref=s.ev(x,2)
    target=s.kinetic(ref)[0]
    grad=ref[0,5:]
    length=1/np.linalg.norm(grad)
    normal=grad*length
    def values(y):
        w=s.ev(y,0)
        ratio=w[:,1]*ref[0,1]*np.exp(w[:,0]-ref[0,0])
        return ratio,ratio[:,None]*w[:,5:]
    def directional(t):
        z,d=values(x+(normal*t*length).reshape(1,s.n,2))
        return [t,z[0],length*d[0]@normal]
    normalTest=[directional(t) for t in (-1.2,-.8,0.,1.)]
    # Large intervals can straddle a radial cutoff even when the determinant sign
    # stays fixed. Derivatives of the signed amplitude are finite through a simple zero.
    rows=[]
    eye=np.eye(len(grad))
    rot=np.vstack((np.c_[eye[::2]+eye[1::2]],np.c_[eye[::2]-eye[1::2]]))/np.sqrt(2.)
    for j,basis in enumerate([eye,rot]):
        eq(basis@basis.T,eye,1.e-12)
        for h in (.001,.0005,.00025,.000125,.0000625):
            z=[]
            d=[]
            for a in (-2,-1,1,2):
                y=x+(h*a*basis).reshape(-1,s.n,2)
                v,g=values(y)
                z.append(v)
                d.append((basis*g).sum(1))
            def D(a):
                return (a[0]-8*a[1]+8*a[2]-a[3])/(12*h)
            # Two independent stencils, on signed values and on first derivatives.
            trace=(-z[0]+16*z[1]-30+16*z[2]-z[3])/(12*h*h)
            diff=-s.K*(trace-D(d))
            rows.append(dict(h=h,rot=j,kineticValueError=-s.K*trace.sum()-target,
                        kineticDivergenceError=-s.K*D(d).sum()-target,
                        maxValueGradientError=abs(D(z)-basis@grad).max(),
                        worstAxis=int(abs(diff).argmax()),worstMismatch=abs(diff).max(),
                        crossings=int((np.asarray(z)<0).sum())))
    final=max(abs(a['kineticDivergenceError']) for a in rows if a['h']<=.000125)
    return dict(kinetic=target,gradientNorm=1/length,distanceEstimate=length,normal=normalTest,
                stencils=rows,finalError=final,passDivergence=bool(final<.001))

def run(path):
    tick=time.monotonic()
    key=path.stem[4:]
    a=read(path)
    if a['passed']:
        return
    meta=dict(tail=sha(path),source=sha(Path(__file__)))
    dest=OUT/('refine'+key+'.json')
    if dest.exists():
        assert read(dest)['meta']==meta
        return
    c=read(OUT/(key+'.json'))['cfg']
    n,p,t,arm,r=[c[k] for k in ('n','phase','tw','arm','rep')]
    s=Trial(n,p,t,arm)
    x,y,d=load(arm,n,p,t,r)
    tests=[]
    for v in a['checks']:
        if all(v[k] for k in ('gradPass','kineticPass','balancePass')):
            continue
        i,j=v['index']
        eq(v['row'],y[i,j])
        X=x[i,j][None]
        if s.crystal:
            anchor,h=bridge.shifts(s.parent,np.prod(x.shape[:2]),c['shift'])
            k=i*x.shape[1]+j
            mid=X-anchor[k]*h[k]/2
            pts=[mid-h[k]/2,mid+h[k]/2]
        else:
            pts=[X]
        res=[check(s,z) for z in pts]
        eq(np.mean([z['kinetic'] for z in res]),y[i,j,2])
        tests.append(dict(index=v['index'],points=res))
        print(key,i,j,[z['finalError'] for z in res])
    compact(dest,dict(key=key,tests=tests,meta=meta,seconds=time.monotonic()-tick,
                      peakKiB=resource.getrusage(0).ru_maxrss))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    for path in sorted(OUT.glob('tail*.json')):
        run(path)
