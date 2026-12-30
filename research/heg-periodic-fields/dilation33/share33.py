# SPDX-License-Identifier: Apache-2.0
"""Cross-size transfer and preassigned half-sharing. No fit, resampling or selection."""
import time
import resource
import argparse
from pathlib import Path
from itertools import product
import numpy as np
from ledger33 import summarize,OUT,read,digest as sha,sensitivity,check

NAMES=('none','local','other','shared')
SOURCES={'carry':2,'local':0}

def parameters(s):
    from trial33 import Trial,RESCAP
    n,p=s.n,s.phase
    rows=[]
    hashes={}
    trained=set()
    for m in (n,192-n):
        file=OUT/f'fit{m}{p}.json'
        d=read(file)
        assert d['cap']==RESCAP and d['phase']==p and d['n']==m and d['rs']==33
        assert d['fit']['count']==2060
        donor=Trial(m,p,0,'local')
        assert d['models']==donor.models[:-1]
        assert s.basis.labels==donor.basis.labels
        hashes[str(m)]=sha(file)
        rows.append(np.r_[np.asarray(d['fit']['w']),d['fit']['offset']*n/m])
        for j in d['jobs']:
            f=OUT/(j['key']+'.json')
            assert sha(f)==j['source']
            info=read(f)
            ids=info['motion']['chainIDs']+[info['cfg']['seed']]
            if p=='C':
                ids.append(info['cfg']['shift'])
            assert trained.isdisjoint(ids)
            trained.update(ids)
    return np.stack(rows),hashes,trained

def evaluate(s,x,params):
    from trial33 import RESCAP
    from full import transform
    v=params[:,:-1].copy()
    y=s.basis(x,1,v)
    y[:,:,0]-=params[:,-1]
    mid=(y[:,0]+y[:,1])*.5
    blocks=[y[:,0],y[:,1],mid]
    z=np.stack([transform(a,1.,RESCAP) for a in blocks],axis=1)
    return np.concatenate((np.zeros_like(z[:,:1]),z),axis=1)

def test(s,x,params):
    from trial33 import RESCAP,eq
    z=evaluate(s,x,params)
    assert len(x)==1
    eq(z[:,1],s.layers(x,1)[-1])
    # Independent value path for a transported step and the common raw mean.
    v=np.vstack([params,params.mean(0)])
    def amp(x):
        return RESCAP*np.tanh((s.basis(x)@v[:,:-1].T-v[:,-1])/RESCAP)
    eq(z[:,1:,0],amp(x))
    eye=np.eye(s.n*2).reshape(-1,s.n,2)
    diffs=[]
    for h in (.001,.0005):
        a,b,c,d=[amp(x+k*h*eye) for k in (-2,-1,1,2)]
        g=(a-8*b+8*c-d)/(12*h)
        diffs.append(abs(g.T-z[0,1:,2:]).max(axis=1))
    assert max(diffs[-1])<5.e-6,diffs
    return diffs

def run(source,n,p,t):
    from trial33 import Trial,RESCAP
    from sample import load,eq,compact,enrich,ratio_rows,influence,effects,rhat
    tick=time.monotonic()
    key=f'share{source}{n}{p}1{t}'
    path=OUT/(key+'.json')
    x,y,d=load(source,n,p,t,SOURCES[source])
    s=Trial(n,p,t,'local')
    params,models,trained=parameters(s)
    assert trained.isdisjoint(d['motion']['chainIDs']+[d['cfg']['seed'],d['cfg']['shift']])
    meta=dict(key=d['key'],source=sha(OUT/(d['key']+'.json')),script=sha(Path(__file__)),models=models)
    if path.exists():
        assert read(path)['meta']==meta
        return read(path)
    check=test(s,x[1:2,-1],params)
    ref=NAMES.index('none' if source=='carry' else 'local')
    pts=x.reshape(-1,n,2)
    # Translation invariance makes the same positive amplitude ratio valid
    # at all three origins. Use the original signed weight only once.
    obs=[]
    for i in range(0,len(pts),256):
        a=evaluate(s,pts[i:i+256],params)
        delta=a-a[:,ref:ref+1]
        obs.append(np.stack([delta[:,:,0],s.K*(delta[:,:,2:]**2).sum(2)],axis=2))
    z=np.concatenate(obs).reshape(*x.shape[:2],len(NAMES),2)
    w,e,T,B,old,U,P,br,pin,qi=y.transpose(2,0,1)
    if ref==1:
        eq(z[:,:,0,0],-U)
        eq(z[:,:,0,1],P)
    obj={}
    inf={}
    mix={}
    for j,k in enumerate(NAMES):
        u,m=z[:,:,j].transpose(2,0,1)
        assert abs(u).max()<=2*RESCAP and m.min()>=0
        tilt=w*np.exp(2*u)
        obj[k]=ratio_rows(e+m,tilt)
        obj[k+'Price']=ratio_rows(m,tilt)
        inf[k]=effects(e+m,tilt)
        if j!=ref:
            mix[k]=dict(rhat=rhat(np.exp(u)),lim=[u.min(),u.max()],
                        rms=np.mean(u*u)**.5)
    if ref==1:
        obj['directPrior']=ratio_rows(old,w*np.exp(-2*U))
    forms={k:{k:1} for k in obj}
    if ref==1:
        forms['null']={'none':1,'directPrior':-1}
    effectsByPair={}
    for left,right,label in [('none','local','localGain'),('none','other','otherGain'),
                             ('none','shared','sharedGain'),('local','other','transfer'),
                             ('local','shared','sharing'),('other','shared','overOther')]:
        forms[label]={left:1,right:-1}
        effectsByPair[label]=influence(inf[left]-inf[right],y)
    sec=time.monotonic()-tick
    est=enrich(obj,forms,sec+d['seconds'],['null'] if ref==1 else [])
    for k,v in mix.items():
        if v['rhat'] is None or v['rhat']>1.01:
            est['flags'].append([k,'ratioRhat',v['rhat']])
    for k,v in effectsByPair.items():
        if v['squareShare']>.1:
            est['flags'].append([k,'influence',v['squareShare']])
    eq(est['stats'][NAMES[ref]]['value'],d['stats']['E']['value'])
    if source=='carry':
        prev=read(OUT/('test'+d['key']+'.json'))
        eq(est['stats']['localGain']['value'],prev['stats']['localGain']['value'])
    else:
        # Same reverse tilt as the old card. The kinetic-price residual of
        # that ratio, times its norm correction, is a separate null check.
        eq(est['weights']['none']['ESS'],d['weights']['baseline']['ESS'])
        eq(est['stats']['directPrior']['value'],d['stats']['baseline']['value'])
        scale=est['weights']['none']['mean']/w.mean()
        eq(est['stats']['null']['value'][0]*scale,d['stats']['reverse']['value'][0])
    out=dict(**est,key=key,meta=meta,checks=check,influence=effectsByPair,ratio=mix,
             seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(path,out)
    print(key,round(out['seconds'],2),*[out['stats'][k]['value'] for k in ('transfer','sharing')],flush=True)
    return out

def reduce_all():
    import json
    file=OUT/'shared.json'
    used=set()
    report={}
    for n in (64,128):
        report[n]={}
        for source,i in SOURCES.items():
            jobs={}
            for p,t in product('GC',(0,1)):
                d=read(OUT/f'share{source}{n}{p}1{t}.json')
                assert d['meta']['script']==sha(Path(__file__))
                k=d['meta']['key']
                card=read(OUT/(k+'.json'))
                assert sha(OUT/(k+'.json'))==d['meta']['source']
                assert k==f'{source}{n}{p}1{t}r{i}'
                assert d['key']==f'share{source}{n}{p}1{t}'
                assert max(d['checks'][-1])<5.e-6
                check(d['stats'][source if source=='local' else 'none']['value'],card['stats']['E']['value'])
                if source=='carry':
                    check(d['stats']['localGain']['value'],read(OUT/('test'+k+'.json'))['stats']['localGain']['value'])
                else:
                    check(d['stats']['directPrior']['value'],card['stats']['baseline']['value'])
                for m,h in d['meta']['models'].items():
                    assert sha(OUT/f'fit{m}{p}.json')==h
                ids=card['motion']['chainIDs']+[card['cfg']['seed']]
                if p=='C':
                    ids.append(card['cfg']['shift'])
                assert used.isdisjoint(ids)
                used.update(ids)
                jobs[i,p,t]=d
            keys=(*NAMES,'localGain','otherGain','sharedGain','transfer','sharing','overOther')
            if source=='local':
                keys+=('null',)
            out=summarize(jobs,keys)
            # Full paired deletions on each transfer contrast.
            for label in ('all','10','11'):
                subset={k:v for k,v in jobs.items() if label=='all' or int(label)==10+k[2]}
                for phase in ('G','C','gap'):
                    for k in ('transfer','sharing','sharedGain','otherGain'):
                        r=out[label][phase][k]
                        r['delete']=sensitivity(subset,phase,k)
                        v,se=r['value']
                        r['clears']=bool(v>=.01 and v>3*max(se,r['maxBlockSE']))
            report[n][source]=out
            for p in 'GC':
                print(n,source,p,*(out['all'][p][k]['value'] for k in keys[4:9]))
    if file.exists():
        assert read(file)==json.loads(json.dumps(report,default=lambda v:v.tolist(),allow_nan=False))
    else:
        with file.open('x') as f:
            f.write(json.dumps(report,default=lambda v:v.tolist(),allow_nan=False,separators=(',',':'))+'\n')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('source',choices=(*SOURCES,'reduce'))
    a=ap.parse_args()
    if a.source=='reduce':
        reduce_all()
    else:
        for n,p,t in product((64,128),'GC',(0,1)):
            run(a.source,n,p,t)
