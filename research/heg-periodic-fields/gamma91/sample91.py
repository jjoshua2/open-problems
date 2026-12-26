"""Pinned Gamma crystal at N=91 and translated controls."""
import argparse, hashlib, json, resource, time
from pathlib import Path
import numpy as np
from crystal91 import Basis91,Crystal91
from plane import data,out
from sample2 import sample
from stats31 import summarize,ratio_rows


def dump(k,obj):
    path=Path('gamma91/data',k+'.json')
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=1,allow_nan=False,default=lambda a:a.tolist())+'\n')
    tmp.replace(path)


def sha(k):
    return hashlib.sha256(Path('day/data',k+'.json').read_bytes()).hexdigest()


def initialize(tag,source='mxC128r33Refit'):
    d=data(source)
    p=np.array(d['params'])
    assert d['spin']=='polar' and d['n']==128 and d['rs']==33
    factor=np.sqrt(40./33.)
    p[:19]*=factor
    p[[39,72,98]]*=91./128.
    p[99]=91
    p[101:104]=0
    p[104]=1
    base=Basis91(mesh=128,cut=1.3)
    full=Basis91(mesh=91,cut=1.3)
    assert d['names']==base.names
    w=base.expand(np.array(d['w'])*factor,full)
    probe=np.random.default_rng(51700000).normal(size=(3,91,2))
    a=base.ev(probe,np.array(d['w'])*factor)
    b=full.ev(probe,w)
    np.testing.assert_allclose(a,b,atol=5e-9)
    row=dict(n=91,rs=40,spin='polar',params=p,basis=dict(mesh=91,cut=1.3),
             names=full.names,w=w,parent=source,parentSHA=sha(source),
             expandError=float(abs(a-b).max()))
    assert not Path('day/data',tag+'.json').exists()
    out(tag,row)


def prepare(s,rng,m):
    y=np.zeros((m,91,2))
    bad=np.arange(m)
    for attempt in range(100):
        x=np.array([rng.permutation(s.site) for _ in bad])
        x+=rng.normal(size=x.shape)*np.where(bad%2,.142,.36)[:,None,None]
        z=s.ev(x)
        ok=(abs(z[:,1])==1)&(np.max(abs(z[:,5:]),axis=1)<16)&np.isfinite(z).all(1)
        y[bad[ok]]=x[ok]
        bad=bad[~ok]
        if not len(bad):
            s.attempts=attempt+1
            return y
    raise ValueError('unable to draw regular starts')


def power(s,x):
    G=2*np.pi*np.linalg.inv(s.unit.T)
    return (abs(np.exp(1j*(x@np.vstack([G,G.sum(0)]).T)).mean(1))**2).mean(1)


def diagnostics(s,x):
    rows=[]
    for a in x:
        z=s.ev(a,2)
        t=s.kinetic(z)
        e=t+z[:,4]
        b=t-s.K*(z[:,5:]**2).sum(1)
        cm=s.K/s.n*np.square(z[:,5:].reshape(-1,s.n,2).sum(1)).sum(1)
        assert np.isfinite(z).all() and np.all(abs(z[:,1])==1)
        rows.append(np.c_[np.ones(len(e)),e,t,b,e,b,cm,power(s,a)])
    return np.stack(rows)


def signs(s,x):
    z=s.ev(x,2)
    r=[]
    for change in [*s.unit,*s.L,'perm','wrap0','wrap1']:
        v=x.copy()
        flip=1
        if isinstance(change,str):
            if change=='perm':
                v[:,[0,1]]=v[:,[1,0]]
                flip=-1
            else:
                v[:,0]+=s.L[int(change[-1])]
        else:
            v+=change
        h=s.ev(v,2)
        np.testing.assert_array_equal(h[:,1],flip*z[:,1])
        g=h[:,5:].reshape(-1,s.n,2)
        if isinstance(change,str) and change=='perm':
            g[:,[0,1]]=g[:,[1,0]]
        err=abs(z-h).max(0)
        r.append([err[0],err[2],err[4],max(err[5:])])
    assert np.max(r)<1.e-5,r
    return np.max(r,axis=0)


def draw(key,model,seed,count,burn,step,leaps,m=12):
    tic=time.monotonic()
    s=Crystal91(model)
    s.start=lambda rng,m:prepare(s,rng,m)
    s.original=False
    s.pure=False
    raw=Path('work/day',key+'.npz')
    assert not raw.exists(),key
    assert s.n==91 and s.rs==40 and s.p[99]==91 and s.p[104]==1
    np.testing.assert_allclose(np.linalg.det(s.L),np.pi*91)
    x,accept,rev=sample(s,seed,m,burn,count,step,leaps,.18)
    print('draw',key,accept,time.monotonic()-tic,flush=True)
    err=signs(s,x[:,0])
    rows=diagnostics(s,x)
    _,e,t,b,_,_,cm,star=rows.transpose(2,0,1)
    ones=np.ones_like(e)
    stats=summarize({k:ratio_rows(v,ones) for k,v in dict(E=e,T=t,V=e-t,B=b,CM=cm,Bragg=star).items()})
    changes=(np.diff(star,axis=1)!=0).sum(1)
    ids=[hashlib.sha256(np.ascontiguousarray(a)).hexdigest() for a in x]
    seconds=time.monotonic()-tic
    valid=bool(min(changes)>.3*count and len(set(ids))==m)
    result=dict(name=key,fit=model,modelSHA256=sha(model),n=s.n,rs=s.rs,tw=0,
            twist='Gamma',spin='polar',p=s.p,chainCount=m,burn=burn,step=step,
            jitter=.18,leaps=leaps,seed=seed,attempts=s.attempts,accept=accept,rev=rev,
            seconds=seconds,peakKiB=resource.getrusage(0).ru_maxrss,
            valid=valid,changes=changes,chainIDs=ids,wrapAndPermutationError=err,
            E=stats['stats']['E']['value'],T=stats['stats']['T']['value'],
            balance=stats['stats']['B']['value'],**stats)
    with raw.with_suffix('.tmp').open('wb') as f:
        np.savez(f,x=x,rows=rows)
    raw.with_suffix('.tmp').replace(raw)
    out(key,result)
    print(key,'pinned E B CM Bragg',*[np.round(stats['stats'][k]['value'],5)
          for k in ['E','B','CM','Bragg']],round(seconds,1),flush=True)
    assert valid,key


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('key')
    arg.add_argument('model',nargs='?')
    arg.add_argument('--seed',type=int)
    arg.add_argument('--init',action='store_true')
    arg.add_argument('--count',type=int,default=1536)
    arg.add_argument('--burn',type=int,default=896)
    arg.add_argument('--step',type=float,default=.093)
    arg.add_argument('--leaps',type=int,default=6)
    a=arg.parse_args()
    if a.init:
        initialize(a.key)
    else:
        assert a.seed is not None and a.model
        draw(a.key,a.model,a.seed,a.count,a.burn,a.step,a.leaps)
