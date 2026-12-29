# SPDX-License-Identifier: Apache-2.0
"""Independent crowding stress test. No initial rejection and no drift in proposals."""
import time
import sys
import numpy as np
from base21 import Parent,OUT,N,RS,K,L,q,compact,read,_motion,ratio_rows,enrich,settings,save,Path,sha
from precision21 import starts

def stress(key,seed,m=96,burn=2048,count=1024):
    tick=time.monotonic()
    report=read(OUT/(key+'build.json'))
    s=Parent(key)
    assert s.ids[0]==report['checkpoint']
    # Dynamics uses log0 alone. Carry all failed kinetic checks forward,
    # and never use crowd stress trajectories to rank candidate energies.
    for kind in ('main','strict'):
        probe=report[kind]['summary']
        assert probe['signs']==0 and probe['maxRelativeLog']<1.e-7 and probe['maxGradient']<1.e-6
        assert report[kind]['groups']['direct']['kinetic']<.0001
    name=key+'crowd'
    assert not (OUT/(name+'.json')).exists()
    rng=np.random.default_rng(seed)
    x=starts(rng,m)
    def log(x):
        u=s.model.run(s.p,RS*x.reshape(len(x),-1),0)[0]
        assert np.all(np.isfinite(u))
        return u
    l=log(x)
    modes=['uniform','squeezed','grid','clusters']
    steps=[(.10,True),(.50,False),(.50,False),(.50,False)]
    accepted=np.zeros((m,len(steps)))
    ar=np.arange(m)
    snapshots={}
    X=np.empty((m,count,N,2))
    for i in range(burn+count):
        if i in (0,4,16,64,256,1024,burn,burn+count-1):
            snapshots[str(i)]=dict(log=l.copy(),order=abs(np.exp((2j*np.pi/L)*x).mean(1)).max(1)**2)
            print(key,i,[np.round(np.quantile(l[h::4],[0,.5,1]),2).tolist() for h in range(4)],flush=True)
        for k,(step,allmove) in enumerate(steps):
            if allmove:
                y=x+rng.normal(size=x.shape)*step
            else:
                y=x.copy()
                y[ar,rng.integers(0,N,size=m)]+=rng.normal(size=(m,2))*step
            w=log(y)
            hit=np.log(rng.random(m))<2*(w-l)
            x[hit],l[hit]=y[hit],w[hit]
            if i>=burn: accepted[:,k]+=hit
        if i>=burn:
            X[:,i-burn]=x
    gen=time.monotonic()-tick
    np.testing.assert_allclose(log(x),l,atol=1.e-7,rtol=0)
    chunks=[]
    for pts in np.array_split(X.reshape(-1,N,2),count*m//512):
        z,e,t=s.evaluate(pts)
        v=q(z)
        chunks.append(np.c_[np.ones(len(z)),e,t,t-K*v,v/N,z[:,:2],z[:,5:]])
    y=np.concatenate(chunks).reshape(m,count,-1)
    assert np.isfinite(y).all()
    def summary(data):
        w,e,t,b,r,l=data[:,:,:6].transpose(2,0,1)
        obj={k:ratio_rows(v,w) for k,v in dict(E=e,T=t,B=b,log=l,tail=r>30).items()}
        return enrich(obj,{k:{k:1} for k in obj},time.monotonic()-tick,['B'])
    d=summary(y)
    strata={}
    for h,label in enumerate(modes):
        z=summary(y[h::4])
        strata[label]={k:v for k,v in z.items() if k in ('stats','flags')}
        print(label,z['stats']['E']['value'],z['stats']['log']['value'],z['flags'])
    cfg=settings(s,seed,False,burn,count,m)
    for f in ('step','leaps'):
        del cfg[f]
    cfg.update(steps=[list(v) for v in steps],starts=modes)
    for p in ('window21/crowd21.py','window21/precision21.py'):
        cfg['code'][p]=sha(Path(p))
    card=dict(**d,diagnosticOnly=True,buildChecks=[report[k]['summary'] for k in ('main','strict')],
              seconds=time.monotonic()-tick,sampleSeconds=gen,info=dict(accept=accepted/count),
              motion=_motion(X,name),snapshots=snapshots,strata=strata,chainLog=y[:,:,5].mean(1))
    if key=='star' and (Path('work/window21/pre-crowd.npz')).exists():
        with np.load('work/window21/pre-crowd.npz',allow_pickle=False) as earlier:
            assert np.array_equal(X,earlier['x']) and np.array_equal(y,earlier['rows'])
            print('Matches the initial raw bank before the metadata error')
    save(name,cfg,X,y,card)
    print(name,d['stats']['E']['value'],d['stats']['B']['value'],d['flags'],card['motion']['minFrequency'])

if __name__=='__main__':
    assert __debug__
    for key in sys.argv[1:]:
        stress(key,21990001+['star','rounds','regular'].index(key))
