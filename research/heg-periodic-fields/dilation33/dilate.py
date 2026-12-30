# SPDX-License-Identifier: Apache-2.0
"""Two-sided change of parent, including different anchor proposals, at fixed H(33)."""
import argparse
from itertools import product
import json
from pathlib import Path
import time
import resource
import numpy as np
from scipy.special import expit
import bridge
from bounded import MASS
from umbrella import q
from uncertainty import _motion,_blocks,_autocov
from sample import load,eq,read,compact,sha
from trial33 import Trial,RS,OUT,WORK

I=(0,1)
NAMES=('overlap','null','controlled','raw')
D=Path('range12/data')
# Each row contains the seven fields of motion.bridge, signed amplitudes
# at both ends divided by sqrt(D), and endpoint kinetic energies at 33.
LEFT,RIGHT,TL,TR=range(7,11)

def donor(root,n,p,t,s):
    key=f'target{n}{p}1{t}'
    d=read(D/(key+'.json'))
    bank=root/(key+'.npz')
    assert sha(bank)==d['bank']
    with np.load(bank,allow_pickle=False) as f:
        x,y=f['x'],f['rows']
        assert json.loads(f['meta'].item())==d['cfg']
    c=d['cfg']
    seed=82000001+100*(n==128)+10*(p=='C')+2*t
    assert (c['n'],c['tw'],c['phase'],c['rs'],c['seed'])==(n,t,p,32,seed)
    assert c['shift']==(seed+200000 if p=='C' else None) and c['guide'] and not c['smoke']
    assert c['window']==sha(Path('range12/target.py')) and c['variant']=='s63low'
    assert c['code']==sha(Path('flex24/innerdirect.py'))
    assert c['models']==s.models[:2]+[sha(Path(f'flex24/data/inner{p}.json'))]+s.models[2:]
    assert x.shape==(12,4096,n,2) and y.shape==(12,4096,12)
    assert x.dtype==y.dtype==np.float64 and np.isfinite(y).all() and _motion(x,key)==d['motion']
    return x,y,d

def row(s,mid,h):
    scale=s.rs/RS
    a,b=s.fields(mid,2)
    dress=a+b
    # V is independent of the uniform shift.
    m=s.parent.ev(mid,2)
    V=m[:,4]*scale
    den=2*m[:,0]+np.log1p(q(m)/(3*s.n))
    l=r=m
    if s.crystal:
        l,r=[s.parent.ev(mid+f*h[:,None,:],1) for f in (-.5,.5)]
        den+=np.log(MASS)+bridge.log_gaussian(s.parent,h)
        for v in (l,r):
            end=np.log((1-MASS)/2)+2*v[:,0]+np.log1p(q(v)/(3*s.n))
            den=np.logaddexp(den,end)
    assert np.all(abs(l[:,1]*r[:,1])==1)
    # D and each amplitude share the same positive translation-invariant dressing.
    L,R=[v[:,1]*np.exp(v[:,0]-.5*den) for v in (l,r)]
    assert max(abs(L).max(),abs(R).max())<=np.sqrt(2/(1-MASS))+1.e-9
    left,right=[s.dress(v,dress) for v in (l,r)]
    tl,tr=[s.kinetic(v)*scale**2 for v in (left,right)]
    T=.5*(tl+tr)
    B=T-s.K*scale**2*np.einsum('ij,ij->i',left[:,5:],right[:,5:])
    return np.c_[den+2*dress[:,0],L*R,T+V,T,B,l[:,1],r[:,1],L,R,tl,tr]

def replay(states,i,x,y,d):
    src=states[i]
    z=x.reshape(-1,src.n,2)
    if src.crystal:
        a,h=bridge.shifts(src.parent,len(z),d['cfg']['shift'])
    out=[]
    for u in range(0,len(z),128):
        sl=slice(u,u+128)
        m=z[sl]
        delta=None
        if src.crystal:
            delta=h[sl]
            m=m-a[sl,None,None]*delta[:,None,:]/2
        out.append(np.stack([row(s,m,delta) for s in states],axis=1))
    both=np.concatenate(out).reshape(*x.shape[:2],2,11)
    # Test both potential evaluations and each bank's own weights and local energies.
    v=both[...,2]-both[...,3]
    eq(v[...,0],v[...,1],2.e-7)
    scale=src.rs/RS
    truth=y[:,:,:4].copy()
    truth[:,:,1]=scale*(y[:,:,1]-y[:,:,2])+scale**2*y[:,:,2]
    truth[:,:,2:]*=scale**2
    calc=both[:,:,i,1:5]
    err=np.max(abs(truth-calc)/(1+abs(truth)),axis=(0,1))
    assert np.isfinite(both).all() and np.max(err)<2.e-6,err
    return both,err

def mixed(rows,detail=False):
    # Include the uncertainty in the BAR root. Each source retains mass 1/2
    # even on deletion of a chain. Same root as the direct comparison.
    mix=bridge.mixture
    gain=bridge.estimate([v[...,:7] for v in rows],detail)
    if detail:
        gain,inf,_=gain
    u=gain[-1]
    moments=[]
    posts=[]
    for z in rows:
        x=z[...,1,0]-z[...,0,0]-u
        a,b=expit(-x),expit(x)
        A,B=z[:,:,0],z[:,:,1]
        f=A[...,LEFT]*B[...,RIGHT]
        g=A[...,RIGHT]*B[...,LEFT]
        # V cancels exactly in the pointwise cross commutator.
        cross=f*(A[...,TL]-B[...,TR])+g*(A[...,TR]-B[...,TL])
        moments.append(np.stack([2*a*A[...,1],2*b*B[...,1],
                                  np.sqrt(a*b)*(f+g),np.sqrt(a*b)*cross],axis=-1))
        posts.append((a,b))
    norm=mix(moments)
    scale=np.sqrt(norm[0]*norm[1])
    ov,null=norm[2:]/scale
    value=np.array([ov,null,gain[2]-null,gain[2]])
    if not detail:
        return value
    # Differentiate the ratios and the implicit normalization equation.
    diff=[]
    for m,(a,b) in zip(moments,posts):
        diff.append(m*np.stack([b,-a,.5*(b-a),.5*(b-a)],axis=-1))
    slope=mix(diff)
    curve=mix([a*b for a,b in posts])
    out=[]
    for m,(a,b),v in zip(moments,posts,inf):
        y=m+(b-.5)[...,None]*slope/curve
        dlog=.5*(y[...,:2]/norm[:2]).sum(2)
        ds,dc=((y[...,2:]-dlog[...,None]*norm[2:])/scale).transpose(2,0,1)
        out.append(np.stack([ds,dc,v[...,2]-dc,v[...,2]],axis=-1))
    return value,out

def jack(rows):
    loo=[]
    for i,r in enumerate(rows):
        delete=[]
        for k in range(len(r)):
            x=list(rows)
            x[i]=np.delete(r,k,axis=0)
            delete.append(mixed(x))
        loo.append(np.array(delete))
    return mixed(rows),loo

def summarize(rows):
    ref=bridge.summarize([v[...,:7] for v in rows])
    value,influence=mixed(rows,True)
    _,loo=jack(rows)
    se=lambda dels:np.sqrt(bridge.covariance(dels).diagonal())
    sigma=se(loo)
    eq([value[-1],sigma[-1]],ref['stats']['gain']['value'])
    start=[jack([v[i::2] for v in rows]) for i in I]
    timepart=[jack([np.split(v,2,axis=1)[i] for v in rows]) for i in I]
    first=np.hypot(*[se(s[1]) for s in start])
    early=se([a-b for a,b in zip(timepart[0][1],timepart[1][1])])
    blocks={str(b):.5*np.sqrt(sum(_blocks(v,b)/np.prod(v.shape[:2]) for v in influence))
            for b in (4,16,64,256,512,1024,2048) if min(v.shape[1] for v in rows)>=2*b}
    lags=[_autocov(v)[1] for v in influence]
    lagse=.5*np.linalg.norm([a['lagSE'] for a in lags],axis=0)
    stats={}
    for j,k in enumerate(NAMES):
        stats[k]=dict(value=[value[j],sigma[j]],lagSE=lagse[j],tau=[d['tau'][j] for d in lags],
                lagLimit=any(d['atLimit'][j] for d in lags),blocks={b:z[j] for b,z in blocks.items()},
                maxBlockSE=max(u[j] for u in blocks.values()),
                start=[start[0][0][j]-start[1][0][j],first[j]],
                time=[timepart[0][0][j]-timepart[1][0][j],early[j]],
                influenceTail=[np.quantile(abs(h[...,j]-h[...,j].mean()),[.99,.999,1]) for h in influence],
                maxDelete=max(abs(d[:,j]-value[j]).max() for d in loo))
        for f in ('time','start')+(('value',) if k=='null' else ()):
            a,s=stats[k][f]
            if abs(a)>max(1.e-8,3*s):
                ref['flags'].append(k+'/'+f)
        if stats[k]['lagLimit']:
            ref['flags'].append(k+'/lag')
    return dict(base=ref,stats=stats,leave=loo)

def check(rows):
    # Identity, interchange of trial labels, and arbitrary rescaling.
    r=[x[:,:32].copy() for x in rows]
    m,inf=mixed(r,True)
    rev=mixed([x[:,:,::-1] for x in r[::-1]])
    eq(m,rev*[1,-1,-1,-1])
    # Add a small point mass to one source. Richardson extrapolation
    # removes the first-order error in the finite difference.
    errors=[]
    for i in I:
        expected=.5*(inf[i][0,0]-inf[i].mean((0,1)))
        one=r[i].reshape(1,-1,2,11)
        def stencil(k):
            clone=list(r)
            clone[i]=np.concatenate([one]*k+[one[:,:1]],axis=1)
            return (mixed(clone)-m)*clone[i].shape[1]
        diff=2*stencil(16)-stencil(8)
        errors.append(abs(expected-diff)/(1+abs(expected)))
    assert np.max(errors)<1.e-5,errors
    for x in r:
        x[...,0,0]+=3200.
        x[...,1,0]-=1410.
    eq(m,mixed(r))
    for x in r:
        x[:,:,1]=x[:,:,0]
    eq(mixed(r),[1,0,0,0])
    return dict(short=m,errors=errors)

def run(root,n,p,t):
    tick=time.monotonic()
    name=f'dilate{n}{p}1{t}'
    file=OUT/(name+'.json')
    states=[Trial(n,p,t,rs=r) for r in (32,33)]
    assert states[0].models[1:]==states[1].models[1:]
    eq(states[0].cell,states[1].cell)
    old,new=donor(root,n,p,t,states[0]),load('carry',n,p,t,0)
    meta=dict(refs=[sha(base/(d['key']+'.json')) for base,(_,_,d) in zip((D,OUT),(old,new))],
              script=sha(Path(__file__)),origins=[old[2]['key'],new[2]['key']])
    assert not set(old[2]['motion']['chainIDs']).intersection(new[2]['motion']['chainIDs'])
    if file.exists():
        assert read(file)['meta']==meta
        return
    jobs=[replay(states,i,*v) for i,v in enumerate((old,new))]
    rows,err=zip(*jobs)
    replaySeconds=time.monotonic()-tick
    print(name,'replay',replaySeconds,err,flush=True)
    tests=check(rows)
    out=summarize(rows)
    compact(file,dict(**out,meta=meta,replayError=err,tests=tests,replaySeconds=replaySeconds,
                      seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))
    print(name,[v['value'] for v in out['stats'].values()],out['base']['flags'],flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('donors',type=Path)
    ap.add_argument('sizes',type=int,nargs='+',choices=(64,128))
    args=ap.parse_args()
    for n,p,t in product(args.sizes,'GC',(0,1)):
        run(args.donors,n,p,t)
