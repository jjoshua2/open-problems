"""Independent D-state comparison and paired checks of shift integration."""
from pathlib import Path
import hashlib
import json
import resource
import sys
import time
import numpy as np
from stats31 import summarize, ratio_rows, write, read, pool, combine
from crystal import job
from uncertainty import _motion
from plane import data, Plane
from gas import Gas
from order import geometry


def archived(name):
    return json.loads(Path('grid/data',name+'.json').read_text())


def tag(p,i,t):
    return f'{p}{i}t1{t}'


def gas_key(i,t):
    return f'umbrellagridG128r31Dt1{t}s{i}'


def load_arm(p,i,t):
    if p=='G':
        key=gas_key(i,t)
        cfg=archived(key)
        assert cfg['rep']==i and cfg['seed']==1602200+10000*i+100*t
        assert cfg['fit']=='gridG128r31D' and cfg['c']==384 and cfg['steps']==6
        assert cfg['count']==8192 and cfg['burn']==1376 and cfg['motion']['minFrequency']>.3
        with np.load(Path('work/grid',key+'.npz'),allow_pickle=False) as a:
            x=a['x']
            y=a['rows']
        assert y.shape==(12,8192,7)
        np.testing.assert_allclose(y[:,:,0],1/(1+y[:,:,4]),atol=1e-13,rtol=0)
        return key,cfg,x,y,None
    key=job(i,t)['name']
    cfg=data(key)
    assert cfg['valid'] and cfg['fit']=='gridC128r31D'
    for k,v in job(i,t).items():
        assert cfg['chainCount' if k=='chains' else k]==v
    with np.load(Path('work/day',key+'.npz'),allow_pickle=False) as a:
        x=a['x']
        old=a['rows']
    with np.load(Path('work/grid','shift'+key+'.npz'),allow_pickle=False) as a:
        y=a['rows']
    assert y.shape==old.shape==(12,8192,8) and abs(y[:,:,0]).max()<=1/.35+1e-10
    np.testing.assert_array_equal(y[:,:,4:],old[:,:,4:])
    return key,cfg,x,y,old


def analyze(p,i,t):
    start=time.monotonic()
    key,cfg,x,y,old=load_arm(p,i,t)
    assert x.shape==(12,8192,128,2) and x.dtype==y.dtype==np.float64
    assert cfg['tw']==t and cfg['rs']==31 and cfg['n']==128
    assert cfg['rev']<1e-6 and np.isfinite(y).all()
    modelhash=hashlib.sha256(Path("day/data",cfg["fit"]+".json").read_bytes()).hexdigest()
    assert modelhash==archived("integrity")[f"grid{p}128r31T1{t}"]["modelSHA256"]
    motion=_motion(x,key)
    assert motion['minFrequency']>.3
    w,e,h,b=y[:,:,:4].transpose(2,0,1)
    s=Gas(128,t,'gasP',cfg['fit'],31) if p=='G' else Plane(128,t,'polar',cfg['fit'],True,31)
    sel=[0,1024,4096,8191]
    z=s.ev(x[:,sel].reshape(-1,128,2),2)
    test=y[:,sel].reshape(len(z),-1)
    kinetic=s.kinetic(z)
    g2=(z[:,5:]**2).sum(1)
    check=np.c_[kinetic+z[:,4],kinetic-s.K*g2,z[:,4]]
    target=np.c_[test[:,1 if p=='G' else 4],test[:,3 if p=='G' else 5],test[:,1]-test[:,2]]
    err=np.max(abs(check-target),0)
    assert err.max()<1e-5,err
    streams=[cfg['seed']]
    seconds=cfg['seconds']
    peak=cfg['peakKiB']
    items={k:ratio_rows(v,w) for k,v in dict(E=e,T=h,V=e-h,B=b,slope=-(e+h)/31).items()}
    star=geometry(128)[1]["Bragg"]
    power=np.array([(abs(np.exp(1j*(q@star.T)).mean(1))**2).mean(1) for q in x])
    items["Bragg"]=ratio_rows(power,w)
    if p=='G':
        assert motion==cfg['motion']
        np.testing.assert_allclose(test[:,4],g2/cfg['c'],rtol=1e-10,atol=1e-10)
        np.testing.assert_allclose(w*b,w*(h+s.K*cfg['c'])-s.K*cfg['c'],atol=1e-8)
        items['tailB']=ratio_rows(b*(y[:,:,4]>20),w)
        items['tailProbability']=ratio_rows((y[:,:,4]>20).astype(float),w)
        info=dict(tailCount=int((y[:,:,4]>20).sum()),maxScoreSquared=cfg['c']*y[:,:,4].max())
    else:
        shift=archived('shift'+key)
        assert shift['seed']==cfg['seed']+7100000
        streams.extend([cfg['seed']+5000000,shift['seed']])
        seconds+=shift["seconds"]
        peak=max(peak,shift["peakKiB"])
        o=old[:,:,0]
        scale=4*np.pi/(s.n*s.p[0]*np.linalg.det(s.cell))
        items['old']=ratio_rows(old[:,:,1],o)
        items['oldB']=ratio_rows(old[:,:,3],o)
        items['normDiff']=ratio_rows(w-scale*o,np.ones_like(o))
        items['centerDiff']=ratio_rows(w*(e+30956)-scale*o*(old[:,:,1]+30956),np.ones_like(o))
        info=dict(scale=scale,pairedBound=shift['checks'])
    forms={k:{k:1} for k in items}
    if p=='C':
        forms['shift']={'E':1,'old':-1}
    result=summarize(items,forms)
    for k,field in [('E','E'),('B','balance'),('T','kinetic')]:
        expected=cfg['stats'][field] if p=='G' else shift[dict(E="new",B="newBalance",T="newT")[k]]
        np.testing.assert_allclose(result['stats'][k]['value'],expected['value'],atol=1e-7,rtol=0)
    if p=='C':
        np.testing.assert_allclose(result['stats']['shift']['value'],shift['shift']['value'],atol=1e-7,rtol=0)
    for rec in result['stats'].values():
        rec['ESSperSecond']=w.size/(seconds*rec['tau'])
    result.update(info=info,key=key,motion=motion,model=cfg['fit'],modelSHA256=modelhash,
                  streams=streams,accept=cfg['accept'],reversal=cfg['rev'],maxError=err,
                  seconds=seconds,peakKiB=peak,postSeconds=time.monotonic()-start,
                  postPeakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    write(tag(p,i,t),result)
    print(key,*(np.round(result['stats'][k]['value'],5) for k in ['E','B','Bragg']),
          round(result['weights']['E']['ESS'],3),flush=True)
    return result


def summary(reps):
    z={(i,p,t):read(tag(p,i,t)) for i in reps for t in (0,1) for p in 'GC'}
    seeds=[s for r in z.values() for s in r['streams']]
    hashes=[s for r in z.values() for s in r['motion']['chainIDs']]
    assert len(set(seeds))==len(seeds) and len(set(hashes))==len(hashes)
    prior={a['seed'] for a in archived('integrity').values()}
    prior.update(archived(q.stem)['seed'] for q in Path('grid/data').glob('umbrella*.json')
                 if not any(q.stem==gas_key(i,t) for i in reps for t in (0,1)))
    assert not prior.intersection(seeds)
    r=pool(z,['E','T','V','B','Bragg','slope'])
    r['projection']={k:combine([(1/(2*len(reps)),z[i,'C',t]['stats'][k])
                          for i in reps for t in (0,1)]) for k in ('shift','normDiff','centerDiff','oldB')}
    r['resources']=dict(draws=sum(a['chains']*a['count'] for a in z.values()),
             seconds=sum(a['seconds'] for a in z.values()),peakKiB=max(a['peakKiB'] for a in z.values()))
    r['checks']=[]
    for k,a in z.items():
        for s in ('E','B','Bragg'):
            h=a['stats'][s]
            for f in ('start','time','value') if s=='B' else ('start','time'):
                b,e=h[f]
                if abs(b)>=3*e:
                    r['checks'].append([k,s,f,b,e])
    write('gap'+''.join(map(str,reps)),r)
    print("gap",r['all']['E']['gap'],r['checks'],flush=True)


if __name__=='__main__':
    reps=list(map(int,sys.argv[2:]))
    assert len(set(reps))==len(reps) and reps
    if sys.argv[1]=='analyze':
        for i in reps:
            for p in 'GC':
                for t in (0,1):
                    analyze(p,i,t)
    else:
        assert sys.argv[1]=='pool'
    summary(reps)
