"""Exchange two particles along a half-circle. Test *pinned* zeros only."""
import sys,time,resource
from pathlib import Path
import numpy as np
from crowd import probe
from joint2 import trial, State
from plane import data
from direct import digest
from readout import write


def check(p,t,names):
    key=f'mx{p}128r31X01{t}'
    d=data(key)
    with np.load('work/day/'+key+'.npz') as f:
        x=f['x'][:,[123,5870]].reshape(-1,128,2)
    old=d['fit']
    states={k:trial(d,k) for k in [old,*names]}
    L=states[old].L
    inv=np.linalg.inv(L)
    # Choose a generic interior pair with separation near one triangular spacing.
    i,j=np.triu_indices(128,k=1)
    sep=np.linalg.norm(x[:,i]-x[:,j],axis=2)
    a=np.argmin(abs(sep-1.75),axis=1)
    i,j=i[a],j[a]
    row=np.arange(len(x))
    mid=(x[row,i]+x[row,j])/2
    delta=x[row,i]-mid
    normal=np.stack([-delta[:,1],delta[:,0]],1)
    def path(f):
        v=np.pi*np.asarray(f).reshape(-1,1)
        h=delta*np.cos(v)+normal*np.sin(v)
        z=x.copy()
        z[row,i],z[row,j]=mid+h,mid-h
        return z
    def near(z):
        dd=z[:,:,None]-z[:,None,:]
        dd-=np.rint(dd@inv)@L
        return (np.linalg.norm(dd,axis=3)+100*np.eye(z.shape[1])).min((1,2))
    report={}
    for name,s in states.items():
        start=State.ev(s,x)
        end=State.ev(s,path(1))
        np.testing.assert_array_equal(start[:,1],-end[:,1])
        err=abs(start[:,0]-end[:,0]).max()
        assert err<1e-8
        lo=np.zeros(len(x))
        hi=np.ones(len(x))
        for _ in range(32):
            f=(lo+hi)/2
            z=State.ev(s,path(f))
            ok=z[:,1]==start[:,1]
            lo=np.where(ok,f,lo)
            hi=np.where(ok,hi,f)
        f=(lo+hi)/2
        if name==old:
            f0=f
            root=path(f0)
        z=State.ev(s,root)
        # Normalize by each model's own endpoint magnitude. A sign at the old
        # root alone would not establish a displacement.
        ratio=z[:,1]*start[:,1]*np.exp(z[:,0]-start[:,0])
        step=2.e-6
        def diff(q):
            a=State.ev(s,path(f0+q))
            return a[:,1]*start[:,1]*np.exp(a[:,0]-start[:,0])
        slope=(diff(step)-diff(-step))/(2*step)
        refine=(diff(step/2)-diff(-step/2))/step
        assert np.isfinite(slope).all() and np.isfinite(ratio).all()
        if name==old:
            slope0=slope
            assert np.max(abs(ratio)/abs(slope0))<2.e-9
        report[name]=dict(hash=digest(name),endpointError=err,root=f,rootDistance=near(path(f)),
              signedAtOld=ratio,localDisplacement=-ratio/slope,shift=f-f0,
              slope=slope,slopeError=abs(refine-slope)/abs(slope))
    return dict(bank=key,old=old,pairs=np.c_[i,j],states=report)

if __name__=='__main__':
    tick=time.monotonic()
    out={}
    for p in 'GC':
        names=['mx'+p+v for v in ['amp','half','flex']]
        for t in (0,1):
            a=check(p,t,names)
            s=a['states']
            ref=s[a['old']]
            amp,half,flex=(s[k] for k in names)
            np.testing.assert_allclose(amp['shift'],0,atol=4e-10)
            clean=(ref['rootDistance']>.3)&(abs(ref['slope'])>1e-6)&(ref['slopeError']<1e-4)
            moved=clean&(abs(flex['shift'])>1e-6)&(abs(flex['localDisplacement'])>1e-6)
            a['clean']=clean
            a['moved']=moved
            a['stress']={}
            for k in names:
                r=probe(trial(data(a['bank']),k))
                a['stress'][k]=r
            print(p,t,int(clean.sum()),int(moved.sum()),np.median(abs(flex['shift'])),
                  [r['flags'] for r in a['stress'].values()],flush=True)
            out[p+'1'+str(t)]=a
    write('node',dict(banks=out,seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))
