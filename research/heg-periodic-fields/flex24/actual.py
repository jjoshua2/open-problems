# SPDX-License-Identifier: Apache-2.0
"""Independent finite differences on the signed full wavefunction, including Flex."""
import json
from pathlib import Path
import time
import resource
import numpy as np

from full import state, N, K, Dressed, check, OUTPUT, compact


def kinetic(s,x,h):
    # Differentiate signed ratios of amplitudes, without the native gradient.
    ref=s.ev(x,2)[0]
    allx=x+np.eye(2*N).reshape(-1,N,2)*h
    delta=allx-x
    pts=x+np.vstack([-2*delta,-delta,delta,2*delta])
    z=np.vstack([s.ev(pts[i:i+128]) for i in range(0,len(pts),128)])
    r=z[:,1]*ref[1]*np.exp(z[:,0]-ref[0])
    l,m,p,q=r.reshape(4,-1)
    grad=(l-8*m+8*p-q)/(12*h)
    lap=(-l+16*m-30+16*p-q).sum()/(12*h*h)
    T=float(s.kinetic(ref[None])[0])
    return dict(step=h,analyticT=T,absoluteError=abs(T+K*lap),flips=int((r<0).sum()),
                gradientError=check(grad,ref[5:],1.e-4))


def trial(p,t):
    f,d,h=state(p,t)
    path=Path('work/day',f'mx{p}128r31A0'+'1'+str(t)+'.npz')
    with np.load(path,allow_pickle=False) as bank:
        x=bank['x'][0,-1:].copy()
    fields={}
    for name,s in [('small',Dressed(f.parent,d)),('full',f)]:
        a=s.ev(x,2)
        b=s.ev(x)
        assert a[0,1]==b[0,1] and abs(a[0,1])==1
        check(a[:,5:],b[:,5:])
        check(a[:,0],b[:,0])
        perms=[]
        for j in range(3):
            y=x.copy()
            order=np.arange(N)
            if j==0:
                order[[0,-1]]=[N-1,0]
                y=y[:,order]
                sign=-1
            else:
                y[:,0]+=s.L[j-1]
                sign=-1 if j==1 or t else 1
            u=s.ev(y,2)
            assert u[0,1]==sign*a[0,1],(p,t,j,u[0,1],a[0,1])
            perms.append([check(u[:,[0,2,4]],a[:,[0,2,4]]),
                          check(u[:,5:].reshape(N,2),a[:,5:].reshape(N,2)[order])])
        fd=[kinetic(s,x,h) for h in (.001,.0005)]
        assert max(u['absoluteError'] for u in fd)<.015, (name,p,t,fd)
        fields[name]=dict(exchangeAndWraps=perms,fd=fd)
        print(p,t,name,[(u['gradientError'],u['absoluteError']) for u in fd],flush=True)
    return fields


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    start=time.monotonic()
    report={p+str(10+t):trial(p,t) for p in 'GC' for t in (0,1)}
    report.update(seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUTPUT/'actual.json',report)
