"""Independent K=0 test at both twists. Uses the retained guided crystal streams."""
from pathlib import Path
import time,resource
import numpy as np
from readout import read, write, ratio_rows, summarize, combine
from plane import Plane, State
from bridge import shifts
from crystalguide import C, N, MASS
from direct import digest


def measure(k):
    a=read(k)
    d=a["cfg"]
    s=Plane(N,d["tw"],"polar",d["fit"],True,d["rs"])
    assert d["sha"]==digest(d["fit"])
    with np.load(Path("work/motion",k+".npz")) as f:
        X,y=f["x"],f["rows"]
    m,t=X.shape[:2]
    anchor,h=shifts(s,t*m,d["shiftSeed"])
    np.testing.assert_array_equal(anchor,y[:,:,13].ravel())
    x=X.reshape(-1,N,2)
    # Positive periodicity of both primitive generators is required for K=0.
    ref=s.ev(x[::t],1)
    period=[]
    for v in s.cell:
        u=s.ev(x[::t]+v,1)
        np.testing.assert_array_equal(u[:,1],ref[:,1])
        error=abs(u-ref).max(0)
        period.append([error[0],error[2],max(error[5:])])
    assert np.max(period)<1e-6
    out=[]
    for j in range(0,len(x),256):
        a=slice(j,j+256)
        middle=x[a]-.5*anchor[a,None,None]*h[a,None,:]
        def sumscore(z):
            # All common Fourier gradients sum to zero by translation invariance.
            v=State.ev(s,z)
            g=v[:,5:].reshape(-1,N,2).sum(1)
            if j==0:
                np.testing.assert_allclose(g[:12],s.ev(z[:12])[:,5:].reshape(-1,N,2).sum(1),atol=1e-9)
            return g
        left=sumscore(middle-h[a,None,:]/2)
        right=sumscore(middle+h[a,None,:]/2)
        pin=sumscore(x[a])
        out.append(s.K/N*np.c_[(left*right).sum(1),(pin*pin).sum(1)])
    proj,pin=np.stack(np.concatenate(out).reshape(m,t,2).transpose(2,0,1))
    w,p=y[:,:,0],y[:,:,5]
    assert np.max(abs(w*proj))<s.K*C/(1-MASS)+1e-5
    r=summarize(dict(CM=ratio_rows(proj,w),pinCM=ratio_rows(pin,p)))
    r.update(key=k,period=period,maximum=np.max(abs(w*proj)))
    return r


if __name__=='__main__':
    tic=time.monotonic()
    a=read('crystalGuide0_1')
    jobs=[measure(k) for k in a['jobs']]
    def report(v):
        return {k:combine([(1/len(v),z['stats'][k]) for z in v]) for k in ['CM','pinCM']}
    r=dict(jobs=jobs,all=report(jobs),twists={str(10+t):report([q for q in jobs if q['key'].endswith(str(t))])
             for t in range(2)},seconds=time.monotonic()-tic,peakKiB=resource.getrusage(0).ru_maxrss)
    write('cmcheck',r)
    print('projected, pinned CM energy',r['all']['CM']['value'],r['all']['pinCM']['value'])
